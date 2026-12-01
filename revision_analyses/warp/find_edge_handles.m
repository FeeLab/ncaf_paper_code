function E = find_edge_handles(stack, isNoiseTrial, noiseOnMs, noiseOffMs, songTonset, opts, trigMs)
%FIND_EDGE_HANDLES Syllable ONSET and OFFSET warp handles (per-edge tuned
% thresholds) and tempo. The same rules decide each handle's time and
% whether it is used, for both edges of every syllable. Full description:
% README_warping.md.
%
%   Every motif gets a warp: none are dropped. Handles are, in template
%   order, onset 1, offset 1, onset 2, offset 2, ... .
%
%   1. Syllables: gap-first segmentation of the mean no-noise loudness
%      profile (segment_mean_profile): gaps first, syllables between them.
%      A syllable's
%      offset is a handle only if a gap follows it (a final syllable that runs
%      to the end of the snippet has no observable offset).
%   2. Search windows. Onset: from the preceding gap minimum (at most maxPreMs
%      before the mean onset) to halfway through the mean syllable. Offset
%      (mirror image): from halfway through the mean syllable to the
%      following gap minimum (at most maxPreMs after the mean offset).
%      Onset = first upward threshold crossing in the window after which the
%      signal stays above threshold for minAboveMs. Offset = last downward
%      crossing in the window before which the signal was above threshold for
%      minAboveMs (the onset detector applied to the time-reversed signal);
%      the offset time is the last column above threshold. Crossings must
%      start/end below threshold, so a gap closed in this motif gives no edge.
%   3. Per-edge signal and threshold, tuned on no-noise motifs: broadband
%      loudness, or a narrowband
%      signal (3 adjacent bands of costBands centred on the band whose edge
%      span - the first (onset) or last (offset) onsetLevelMs of the mean
%      syllable - stands most above its level at the adjacent gap minimum,
%      relative to motif-to-motif SD there). Threshold candidates are
%      gapLevel + threshFracs*(sylLevel - gapLevel), using the adjacent gap
%      (preceding for onsets, following for offsets). Cost: motif-to-motif
%      variance of the band-averaged spectrogram over a FIXED template window
%      after shifting each motif by its edge deviation; [onset - costPreMs,
%      offset] for onsets and [onset, offset + costPreMs] for offsets.
%      Eligible: detects the edge in >= minDetectFrac of the no-noise motifs
%      that contain the syllable, and the median edge lies no more than
%      maxEdgeInsideMs inside the syllable (after the gap-defined onset, or
%      before the gap-defined offset). Edges in the gap are allowed. If none
%      passes, the inside limit is relaxed.
%      Syllable presence: a syllable counts as absent only if it and every
%      later syllable are below the gap-to-syllable midpoint (the song ended);
%      spans mostly covered by the trial's own burst count as present.
%      Absent syllables get no edges. In noise trials, crossings inside the
%      trial's burst (+/- guardMs) are not available; burst length is
%      measured per run (E.burstDurMs) because find_noise_edges caps noiseF.
%      Template handle = median over no-noise motifs. If an offset's template
%      time is not before the next onset's, that offset is not used.
%   4b. Handle selection, identical for noise and no-noise trials: a handle is
%      used only if (ii) its trigger-relative noise overlap is
%      <= maxNoiseOverlapFrac, and (i) it passes a LEAVE-ONE-OUT WARP TEST
%      (loo_handle_gain), or it is already aligned in unwarped time (robust
%      SD of its no-noise deviation <= lockedSdMs). Leave-one-out test: the
%      candidates are the valid handles that pass (ii), cleaned as in step 5.
%      No-noise motifs with the handle are warped (anchor_map + within-motif
%      tempo) with all candidates and with all candidates except this one.
%      The handle passes if the motif-to-motif spectral variance over the
%      stretch between its neighbouring candidates is lower with it
%      (E.warpGain > 0). This replaced an earlier rigid-shift test, which
%      shifted the whole syllable by the handle's deviation and so penalised
%      accurate offsets of long syllables whose onset is already pinned
%      (e.g. 11208 nCAF and 10872 off3). The rigid-shift result is still
%      reported (E.anchorReliableRigid).
%   5. Outliers: clean_anchors (run-level deviation gate, then per-motif
%      linear fit) on all used handles, then each motif's found handles are
%      made strictly increasing (of a conflicting pair, the handle further from
%      the motif's median deviation is removed).
%   6. Tempo: estimate_tempo on the used handles (within-motif only).
%
%   stack         nF x nT x nM spectrograms (spectrogram_highres; 1 ms columns)
%   isNoiseTrial  1 x nM logical (aligned isNoise)
%   noiseOnMs     1 x nM burst onset, ms from song onset (NaN = none detected)
%   noiseOffMs    1 x nM burst offset, ms (NaN = none detected)
%   songTonset    1 x nM motif onset times (s); not used for tempo
%   opts          see defaults below
%   trigMs        (optional) 1 x nM trigger time of each motif, ms from song onset
%
%   Outputs, per handle:
%   E.anchors / E.tmplAnchors (used handles), E.anchorsAll / E.tmplAnchorsAll
%   (all handles; NaN template = handle not valid), E.handleSyl, E.handleType
%   (1 onset, 2 offset), E.handleLabel, E.anchorUsed, E.noiseOverlap,
%   E.anchorReliable, E.anchorLocked, E.warpGain, E.looCostWith,
%   E.looCostWithout, E.anchorReliableRigid, E.costNoShift, E.costChosen,
%   E.edgeThresh, E.edgeSignal, E.edgeBandHz, E.tune, E.nGatedOnsets,
%   E.nOutlierOnsets, E.nOrderRemoved, E.sylPresent (per syllable), E.tempo,
%   E.tempoSource, E.nFound.

    if nargin < 6, opts = struct(); end
    if nargin < 7, trigMs = []; end
    if isfield(opts, 'maxOnsetLateMs') && ~isfield(opts, 'maxEdgeInsideMs')
        opts.maxEdgeInsideMs = opts.maxOnsetLateMs;
    end
    def = struct('gapDepth', 0.6, 'gapEdgeFrac', 0.5, 'minSylHeightFrac', 0.1, 'minSylMs', 8, 'maxPreMs', 60, ...
        'minAboveMs', 5, 'threshFracs', 0.05:0.05:0.95, 'costFeature', 'spectral', ...
        'costBands', 32, 'costPreMs', 10, 'minDetectFrac', 0.9, 'maxResidMs', 10, 'modeGateK', 4, 'lockedSdMs', 1.5, ...
        'onsetLevelMs', 20, 'maxEdgeInsideMs', 10, 'maxNoiseOverlapFrac', 0.05, ...
        'guardMs', 10, 'noiseDurMs', 50, 'tempoRange', [0.8 1.25]);
    fn = fieldnames(def);
    for k = 1:numel(fn)
        if ~isfield(opts, fn{k}), opts.(fn{k}) = def.(fn{k}); end
    end

    [nF, nT, nM] = size(stack);
    isNoiseTrial = logical(isNoiseTrial(:)');
    noiseOnMs  = noiseOnMs(:)';
    noiseOffMs = noiseOffMs(:)';
    songTonset = songTonset(:)';
    assert(numel(isNoiseTrial) == nM && numel(noiseOnMs) == nM && ...
           numel(noiseOffMs) == nM && numel(songTonset) == nM, ...
        'find_edge_handles: per-trial inputs must have one entry per motif');
    q = ~isNoiseTrial;
    qIdx = find(q);
    assert(numel(qIdx) >= 10, 'find_edge_handles: fewer than 10 no-noise trials');

    loud = reshape(sum(stack, 1), nT, nM);       % nT x nM

    %% 1. gap-first segmentation of the mean no-noise loudness profile
    meanLoud = mean(loud(:, q), 2);
    seg = segment_mean_profile(meanLoud, struct('gapDepth', opts.gapDepth, ...
        'gapEdgeFrac', opts.gapEdgeFrac, 'minSylHeightFrac', opts.minSylHeightFrac, ...
        'minSylMs', opts.minSylMs));
    Nsyl = numel(seg.sylOn);
    sylOnMean  = seg.sylOn;                     % 0-based ms
    sylOffMean = seg.sylOff;
    sylDur     = sylOffMean - sylOnMean + 1;
    st = sylOnMean + 1;                         % 1-based columns
    en = sylOffMean + 1;

    %% noise window and per-trial invalid intervals (ms, 0-based)
    nz = isNoiseTrial & ~isnan(noiseOnMs);
    noiseWin = [NaN NaN]; profWin = [NaN NaN];
    % find_noise_edges caps noiseF ~50 ms after the trigger, so the burst
    % length is measured from the data: the half-peak width of the median
    % noise-minus-no-noise loudness aligned to each trial's noise onset.
    burstDurMs = opts.noiseDurMs;
    if sum(nz) >= 5
        lagMs = -20:400;
        Xb = nan(numel(lagMs), sum(nz));
        izs = find(nz);
        for c = 1:numel(izs)
            cols = round(noiseOnMs(izs(c))) + 1 + lagMs;
            v = cols >= 1 & cols <= nT;
            Xb(v, c) = loud(cols(v), izs(c)) - meanLoud(cols(v));
        end
        mb = median(Xb, 2, 'omitnan');
        [pkb, ipb] = max(mb);
        if pkb > 0
            ab = find(mb(ipb:end) < pkb/2, 1, 'first');
            if isempty(ab), ab = numel(mb) - ipb + 2; end
            burstDurMs = max(opts.noiseDurMs, lagMs(ipb + ab - 2));
        end
    end
    burstEnd = max(noiseOffMs, noiseOnMs + burstDurMs);
    if sum(nz) >= 5
        noiseWin = [prctile(noiseOnMs(nz), 1), prctile(burstEnd(nz), 99)];
        dp = mean(loud(:, nz), 2) - meanLoud;
        [pk, ip] = max(dp);
        if pk > 0
            above = dp > pk/2;
            aa = find(~above(1:ip), 1, 'last');  if isempty(aa), aa = 0; end
            bb = find(~above(ip:end), 1, 'first'); if isempty(bb), bb = nT - ip + 2; end
            profWin = [aa, ip + bb - 3];
            noiseWin = [min(noiseWin(1), profWin(1)), max(noiseWin(2), profWin(2))];
        end
    end
    badLo = inf(1, nM); badHi = -inf(1, nM);
    for i = find(isNoiseTrial)
        if ~isnan(noiseOnMs(i))
            badLo(i) = noiseOnMs(i) - opts.guardMs; badHi(i) = burstEnd(i) + opts.guardMs;
        elseif all(~isnan(noiseWin))
            badLo(i) = noiseWin(1) - opts.guardMs; badHi(i) = noiseWin(2) + opts.guardMs;
        end
    end

    %% syllable presence per motif (truncated songs lack the later syllables)
    % A syllable is present if the motif's mean loudness over the syllable's
    % template span (outside its own noise burst) is above the midpoint
    % between the gap level and the mean syllable level. Absent syllables get
    % no onset, and detection rates are computed over motifs that have them.
    % Spans mostly (>50%) covered by the trial's own burst cannot be judged
    % and count as present. A syllable counts as absent only if it and all
    % later syllables are absent (the song ended), so a quiet syllable inside
    % an otherwise complete song is never marked absent.
    rawPresent = true(nM, Nsyl);
    tAll = (1:nT)' - 1;
    for j = 1:Nsyl
        midLv = seg.gapLevel(j) + 0.5*(mean(meanLoud(st(j):en(j))) - seg.gapLevel(j));
        cols = st(j):en(j);
        for i = 1:nM
            v = ~(tAll(cols) >= badLo(i) & tAll(cols) <= badHi(i));
            if mean(v) >= 0.5, rawPresent(i, j) = mean(loud(cols(v), i)) >= midLv; end
        end
    end
    present = fliplr(cumsum(fliplr(rawPresent), 2) > 0);

    %% band features (detection signals and spectral cost)
    nB = min(opts.costBands, nF);
    be = round(linspace(0, nF, nB+1));
    bandFeat = zeros(nB, nT, nM, 'single');
    for k = 1:nB
        bandFeat(k, :, :) = single(mean(stack(be(k)+1:be(k+1), :, :), 1));
    end
    fvec = linspace(8000, 500, nF);                    % spectrogram_highres rows: 8000 Hz first
    bandHz = [fvec(be(2:end)); fvec(be(1:end-1)+1)]';  % [low high] Hz per band
    if strcmpi(opts.costFeature, 'spectral')
        feat = bandFeat;
    else
        feat = reshape(single(loud), 1, nT, nM);
    end
    meanBand = mean(bandFeat(:, :, q), 3);             % nB x nT

    %% 2. handles: onset of every syllable, offset where a gap follows
    hSyl = zeros(1, 0);  hType = zeros(1, 0);
    gapAfter = nan(1, Nsyl);
    for j = 1:Nsyl
        hSyl(end+1) = j;  hType(end+1) = 1; %#ok<AGROW>
        k = find(seg.gaps(:, 1) == en(j) + 1, 1);
        if ~isempty(k)
            gapAfter(j) = seg.gaps(k, 3);
            hSyl(end+1) = j;  hType(end+1) = 2; %#ok<AGROW>
        end
    end
    nH = numel(hSyl);
    typeName = {'on', 'off'};
    handleLabel = arrayfun(@(h) sprintf('%s%d', typeName{hType(h)}, hSyl(h)), 1:nH, 'UniformOutput', false);
    w0 = zeros(1, nH); w1 = zeros(1, nH); edgeMean = zeros(1, nH);
    for h = 1:nH
        j = hSyl(h);
        if hType(h) == 1
            w0(h) = max([1, seg.gapMin(j), st(j) - opts.maxPreMs]);
            w1(h) = min(nT, st(j) + floor(sylDur(j)/2));
            edgeMean(h) = sylOnMean(j);
        else
            w0(h) = max(1, en(j) - floor(sylDur(j)/2));
            w1(h) = min([nT, gapAfter(j), en(j) + opts.maxPreMs]);
            edgeMean(h) = sylOffMean(j);
        end
    end

    %% 3. tune the signal and threshold of each edge on no-noise motifs
    kAbove = max(1, round(opts.minAboveMs));
    fr = opts.threshFracs(:)';
    nTh = numel(fr);
    sigNames = {'broadband', 'narrowband'};
    edgeThresh = zeros(1, nH);
    edgeSignal = cell(1, nH);
    edgeBandHz = nan(nH, 2);
    tune = struct('fracs', {}, 'thresh', {}, 'cost', {}, 'detRate', {}, 'medShift', {}, ...
                  'chosen', {}, 'chosenSignal', {}, 'bandHz', {}, 'nCommon', {}, 'shiftRelaxed', {});
    A = nan(nM, nH);
    costNoShift = nan(1, nH);  costChosen = nan(1, nH);
    for h = 1:nH
        j = hSyl(h);
        if hType(h) == 1
            gm = seg.gapMin(j);
            span = st(j):min(en(j), st(j) + opts.onsetLevelMs - 1);
            relCols = max(1, st(j) - opts.costPreMs):en(j);
            inSign = 1;                         % later than the gap-defined onset = inside the syllable
        else
            gm = gapAfter(j);
            span = max(st(j), en(j) - opts.onsetLevelMs + 1):en(j);
            relCols = st(j):min(nT, en(j) + opts.costPreMs);
            inSign = -1;                        % earlier than the gap-defined offset = inside the syllable
        end
        contrast = mean(meanBand(:, span), 2) - meanBand(:, gm);
        sdGap = std(double(squeeze(bandFeat(:, gm, q))), 0, 2);
        [~, bBest] = max(contrast ./ max(sdGap, eps));
        bIdx = max(1, bBest-1):min(nB, bBest+1);
        sigs = {loud, reshape(mean(bandFeat(bIdx, :, :), 1), nT, nM)};
        mSig = {meanLoud, mean(sigs{2}(:, q), 2)};
        lv = [meanLoud(gm),  mean(meanLoud(st(j):en(j))); ...
              mSig{2}(gm),   mean(mSig{2}(span))];

        th = zeros(2, nTh); detRate = zeros(2, nTh); medShift = nan(2, nTh);
        onQ = cell(1, 2);
        for sg = 1:2
            th(sg, :) = lv(sg, 1) + fr*(lv(sg, 2) - lv(sg, 1));
            onQ{sg} = detect_edges(double(sigs{sg}(:, qIdx)), w0(h), w1(h), th(sg, :), kAbove, ...
                                   badLo(qIdx), badHi(qIdx), hType(h));      % nTh x nQ (ms)
            onQ{sg}(:, ~present(qIdx, j)) = NaN;
            detRate(sg, :) = mean(~isnan(onQ{sg}(:, present(qIdx, j))), 2)';
            medShift(sg, :) = median(onQ{sg}, 2, 'omitnan')' - edgeMean(h);
        end
        elig = detRate >= opts.minDetectFrac & inSign*medShift <= opts.maxEdgeInsideMs;
        relaxed = false;
        if ~any(elig(:))
            elig = detRate >= opts.minDetectFrac;
            relaxed = true;
        end
        if ~any(elig(:))
            elig = detRate == max(detRate(:));
        end
        common = present(qIdx, j)';
        for sg = 1:2
            for t = find(elig(sg, :))
                common = common & ~isnan(onQ{sg}(t, :));
            end
        end
        cost = nan(2, nTh);
        for sg = 1:2
            for t = find(elig(sg, :))
                if sum(common) >= 20, use = common; else, use = ~isnan(onQ{sg}(t, :)); end
                o = onQ{sg}(t, use);
                cost(sg, t) = align_cost(feat(:, :, qIdx(use)), o - round(median(o)), relCols);
            end
        end
        [~, kBest] = min(cost(:));
        [sBest, tBest] = ind2sub(size(cost), kBest);
        if sum(common) >= 20, use = common; else, use = ~isnan(onQ{sBest}(tBest, :)); end
        costNoShift(h) = align_cost(feat(:, :, qIdx(use)), zeros(1, sum(use)), relCols);
        costChosen(h)  = cost(sBest, tBest);
        edgeThresh(h) = th(sBest, tBest);
        edgeSignal{h} = sigNames{sBest};
        if sBest == 2
            edgeBandHz(h, :) = [min(bandHz(bIdx, 1)), max(bandHz(bIdx, 2))];
        end
        tune(h) = struct('fracs', fr, 'thresh', th, 'cost', cost, 'detRate', detRate, ...
            'medShift', medShift, 'chosen', tBest, 'chosenSignal', sBest, ...
            'bandHz', [min(bandHz(bIdx, 1)), max(bandHz(bIdx, 2))], 'nCommon', sum(common), ...
            'shiftRelaxed', relaxed);

        %% 4. edges of all motifs with the chosen signal and threshold
        A(:, h) = detect_edges(double(sigs{sBest}), w0(h), w1(h), edgeThresh(h), kAbove, badLo, badHi, hType(h))';
        A(~present(:, j), h) = NaN;
    end

    % template handles; a handle must be detected, and template handles must increase
    T = round(median(A(q, :), 1, 'omitnan'));
    valid = ~isnan(T);
    assert(all(valid(hType == 1)), 'find_edge_handles: an onset was never detected');
    changed = true;
    while changed
        changed = false;
        v = find(valid);
        k = find(diff(T(v)) <= 0, 1);
        if ~isempty(k)
            pair = v([k k+1]);
            drop = pair(hType(pair) == 2);
            assert(~isempty(drop), 'find_edge_handles: template onsets not increasing');
            valid(drop(1)) = false;
            changed = true;
        end
    end

    %% 4b. use a handle only if it improves alignment (or is already aligned) and lies outside the noise bursts
    noiseOverlap = nan(1, nH);
    nzT = find(isNoiseTrial & ~isnan(noiseOnMs(:)'));
    if isempty(nzT), nzT = find(isNoiseTrial & isfinite(badLo)); end
    useTrig = ~isempty(trigMs);
    if useTrig
        trigMs = trigMs(:)';
        lo = badLo(nzT) - trigMs(nzT);  hi = badHi(nzT) - trigMs(nzT);
        ok = isfinite(lo) & isfinite(hi);  lo = lo(ok);  hi = hi(ok);
    else
        lo = badLo(nzT);  hi = badHi(nzT);
    end
    for h = find(valid)
        a = A(q, h);
        if useTrig, a = a - trigMs(q)'; end
        a = sort(a(~isnan(a)));
        noiseOverlap(h) = 0;
        if isempty(lo) || isempty(a), continue; end
        cnt = zeros(numel(lo), 1);
        for k = 1:numel(lo)
            cnt(k) = sum(a >= lo(k) & a <= hi(k));
        end
        noiseOverlap(h) = mean(cnt) / numel(a);
    end
    anchorLocked = false(1, nH);
    for h = find(valid)
        dq = A(q, h) - T(h);  dq = dq(~isnan(dq));
        if numel(dq) >= 10
            anchorLocked(h) = 1.4826*median(abs(dq - median(dq))) <= opts.lockedSdMs;
        end
    end
    % Leave-one-out warp test (loo_handle_gain). Candidates are the valid
    % handles outside the noise bursts, after the same outlier cleaning the
    % final warp uses. For each candidate, no-noise motifs are warped with all
    % candidates and with all but this one; the handle helps if the
    % motif-to-motif spectral variance between its neighbouring candidates
    % drops. The rigid-shift result (costChosen vs costNoShift) is kept for
    % reference only (anchorReliableRigid).
    noiseOK = valid & noiseOverlap <= opts.maxNoiseOverlapFrac;
    Ac = nan(size(A));
    if any(noiseOK)
        Acand = clean_anchors(A(:, noiseOK), T(noiseOK), isNoiseTrial, opts);
        Ac(:, noiseOK) = enforce_increasing(Acand, T(noiseOK));
    end
    [warpGain, looCostWith, looCostWithout] = loo_handle_gain(feat, Ac, T, q, noiseOK, opts);
    anchorReliable = (warpGain > 0 | anchorLocked) & valid;
    anchorReliableRigid = (costChosen < costNoShift | anchorLocked) & valid;
    anchorUsed = noiseOK & anchorReliable;
    if ~any(anchorUsed)
        ov = noiseOverlap; ov(~valid) = Inf;
        [~, hb] = min(ov);
        anchorUsed(hb) = true;
        warning('find_edge_handles: no handle passes; keeping %s only', handleLabel{hb});
    end
    anchorsAll = A;  tmplAll = T;  tmplAll(~valid) = NaN;
    A = A(:, anchorUsed);  T = T(anchorUsed);

    %% 5. outliers (run-level gate, per-motif fit), then strictly increasing handles per motif
    [A, CI] = clean_anchors(A, T, isNoiseTrial, opts);
    nOutlier = CI.nOutlier;
    nGated = zeros(1, nH);  nGated(anchorUsed) = CI.nGated;
    [A, nOrder] = enforce_increasing(A, T);
    nFound = sum(~isnan(A), 2)';

    %% 6. tempo per motif (within-motif only)
    TP = estimate_tempo(A, T, opts);
    tempo = TP.tempo; tempoSource = TP.source; sOwn = TP.own;

    E = struct('anchors', A, 'tmplAnchors', T, 'tempo', tempo, 'tempoSource', tempoSource, ...
        'handleSyl', hSyl, 'handleType', hType, 'handleLabel', {handleLabel}, 'handleValid', valid, ...
        'anchorUsed', anchorUsed, 'noiseOverlap', noiseOverlap, 'anchorsAll', anchorsAll, ...
        'tmplAnchorsAll', tmplAll, 'anchorReliable', anchorReliable, 'anchorLocked', anchorLocked, ...
        'warpGain', warpGain, 'looCostWith', looCostWith, 'looCostWithout', looCostWithout, ...
        'anchorReliableRigid', anchorReliableRigid, ...
        'costNoShift', costNoShift, 'costChosen', costChosen, 'sylPresent', present, ...
        'burstDurMs', burstDurMs, 'tempoOwn', sOwn, ...
        'nFound', nFound, 'Nsyl', Nsyl, 'nHandles', nH, 'edgeThresh', edgeThresh, 'tune', tune, ...
        'edgeSignal', {edgeSignal}, 'edgeBandHz', edgeBandHz, ...
        'nOutlierOnsets', nOutlier, 'nGatedOnsets', nGated, 'nOrderRemoved', nOrder, ...
        'meanLoud', meanLoud, 'seg', seg, ...
        'sylOnMean', sylOnMean, 'sylOffMean', sylOffMean, 'searchWin', [w0; w1] - 1, ...
        'noiseWinMs', noiseWin, 'noiseProfileWinMs', profWin, 'opts', opts);

    %% diagnostic figure (saved by make_warped_presorted as *_diag_NN.png)
    figure('Visible', 'off', 'Name', 'edge handles', 'Position', [50 50 1100 700]);
    subplot(2, 1, 1);
    tms = 0:nT-1;
    plot(tms, meanLoud, 'k'); hold on;
    if any(nz), plot(tms, mean(loud(:, nz), 2), 'Color', [0.85 0.3 0.1]); end
    yl = ylim;
    for k = 1:size(seg.gaps, 1)
        patch([seg.gaps(k, 1) seg.gaps(k, 2) seg.gaps(k, 2) seg.gaps(k, 1)] - 1, yl([1 1 2 2]), ...
              [0.5 0.5 0.5], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    end
    hCol = [0.2 0.4 0.8; 0.1 0.6 0.2];             % onsets blue, offsets green
    for h = 1:nH
        patch([w0(h) w1(h) w1(h) w0(h)] - 1, yl([1 1 2 2]), hCol(hType(h), :), ...
              'FaceAlpha', 0.06, 'EdgeColor', 'none');
        if strcmp(edgeSignal{h}, 'broadband')
            plot([w0(h) w1(h)] - 1, edgeThresh([h h]), '-', 'Color', hCol(hType(h), :), 'LineWidth', 1.5);
        else
            text(edgeMean(h), yl(2)*0.95, sprintf(' %.0f-%.0f Hz', edgeBandHz(h, 1), edgeBandHz(h, 2)), ...
                 'Color', hCol(hType(h), :), 'FontSize', 8, 'Rotation', 90, 'VerticalAlignment', 'top');
        end
    end
    if all(~isnan(noiseWin))
        patch([noiseWin(1) noiseWin(2) noiseWin(2) noiseWin(1)] + opts.guardMs*[-1 1 1 -1], ...
              yl([1 1 2 2]), [0.85 0.3 0.1], 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    end
    uOn = anchorUsed & hType == 1;  uOff = anchorUsed & hType == 2;
    if any(uOn),  xline(tmplAll(uOn),  '-', 'Color', hCol(1, :)); end
    if any(uOff), xline(tmplAll(uOff), '-', 'Color', hCol(2, :)); end
    dr = ~anchorUsed & valid;
    if any(dr), xline(tmplAll(dr), '--r'); end
    xlabel('time from song onset (ms)'); ylabel('summed log power');
    legend({'no-noise mean', 'noise mean'}, 'Box', 'off', 'Location', 'northwest');
    title(sprintf(['%d syllables, %d handles (blue = onsets, green = offsets: search windows, tuned thresholds, ' ...
        'template times; red dashed = dropped); all used handles found in %d/%d no-noise, %d/%d noise motifs'], ...
        Nsyl, sum(anchorUsed), sum(nFound(q) == numel(T)), sum(q), sum(nFound(~q) == numel(T)), sum(~q)));
    subplot(2, 1, 2); hold on;
    cols = lines(nH);
    lbl = cell(1, nH);
    hL = zeros(1, nH);
    for h = 1:nH
        sg = tune(h).chosenSignal;
        cmin = min(tune(h).cost(:));
        hL(h) = plot(tune(h).fracs, tune(h).cost(sg, :) / cmin, '-o', 'Color', cols(h, :), 'MarkerSize', 3);
        plot(tune(h).fracs, tune(h).cost(3 - sg, :) / cmin, ':', 'Color', cols(h, :));
        plot(tune(h).fracs(tune(h).chosen), 1, 'p', 'Color', cols(h, :), 'MarkerSize', 12, ...
             'MarkerFaceColor', cols(h, :));
        lbl{h} = sprintf('%s %s (det %.0f%%, shift %+.0f ms)', handleLabel{h}, edgeSignal{h}, ...
            100*tune(h).detRate(sg, tune(h).chosen), tune(h).medShift(sg, tune(h).chosen));
    end
    xlabel('threshold (fraction from gap to syllable level)');
    ylabel('alignment cost / minimum');
    legend(hL, lbl, 'Box', 'off', 'Location', 'northeast');
    title(sprintf(['per-edge signal and threshold tuning (solid = chosen signal, dotted = other; ' ...
        '%s cost over fixed window; %d gated, %d outlier, %d order-conflict handles removed)'], ...
        opts.costFeature, sum(nGated), nOutlier, nOrder));
end

function on = detect_edges(sig, w0, w1, th, kAbove, badLo, badHi, type)
% type 1: onsets (detect_onsets). type 2: offsets = onsets of the
% time-reversed signal, returned as the last above-threshold column (0-based ms).
    if type == 1
        on = detect_onsets(sig, w0, w1, th, kAbove, badLo, badHi);
    else
        nT = size(sig, 1);
        r = detect_onsets(sig(end:-1:1, :), nT + 1 - w1, nT + 1 - w0, th, kAbove, ...
                          nT - 1 - badHi, nT - 1 - badLo);
        on = nT - 1 - r;
    end
end

function [A, nRemoved] = enforce_increasing(A, T)
% Each motif's found handles must be strictly increasing in time. Of a
% conflicting neighbouring pair, the handle whose deviation from the template
% is further from the motif's median deviation is removed.
    nRemoved = 0;
    for i = 1:size(A, 1)
        while true
            f = find(~isnan(A(i, :)));
            k = find(diff(A(i, f)) <= 0, 1);
            if isempty(k), break; end
            dev = A(i, f) - T(f);
            md = median(dev);
            pair = [k k+1];
            [~, w] = max(abs(dev(pair) - md));
            A(i, f(pair(w))) = NaN;
            nRemoved = nRemoved + 1;
        end
    end
end

function [st, en] = runs(b)
% start/end indices (1-based) of runs of true in logical column b
    d = diff([false; b(:); false]);
    st = find(d == 1);
    en = find(d == -1) - 1;
end

function on = detect_onsets(loud, w0, w1, th, kAbove, badLo, badHi)
% First upward crossing of each threshold in th within columns w0..w1 that
% stays above threshold for kAbove columns. Crossings within [badLo, badHi]
% (ms) are not allowed. Returns nTh x nM onsets in 0-based ms (NaN = none).
    [nT, nM] = size(loud);
    e = min(nT, w1 + kAbove - 1);
    L = loud(w0:e, :);
    nL = size(L, 1);
    nW = w1 - w0 + 1;
    if w0 > 1
        prev = loud(w0-1, :);
    else
        prev = -inf(1, nM);
    end
    tms = (w0:w1)' - 1;                                     % ms of candidate rows
    bad = tms >= badLo & tms <= badHi;                      % nW x nM
    on = nan(numel(th), nM);
    for t = 1:numel(th)
        Ab = L >= th(t);
        cs = cumsum([zeros(1, nM); Ab], 1);
        r = (1:nW)';
        last = min(r + kAbove - 1, nL);
        P = (cs(last + 1, :) - cs(r, :)) == (last - r + 1);   % above for kAbove columns (or to snippet end)
        prevA = [prev >= th(t); Ab(1:nW-1, :)];
        C = P & ~prevA & ~bad;
        [has, idx] = max(C, [], 1);
        o = reshape(tms(idx), 1, []);
        o(~has) = NaN;
        on(t, :) = o;
    end
end

function c = align_cost(feat, shiftMs, relCols)
% Motif-to-motif variance of the feature over a FIXED template window
% (relCols, 1-based columns), after shifting each motif by its onset
% deviation shiftMs. All candidates are scored on the same stretch of song.
    [nB, nT, n] = size(feat);
    X = nan(nB, numel(relCols), n, 'single');
    for i = 1:n
        cols = relCols + shiftMs(i);
        v = cols >= 1 & cols <= nT;
        X(:, v, i) = feat(:, cols(v), i);
    end
    m = mean(X, 3, 'omitnan');
    c = mean(reshape(mean((X - m).^2, 3, 'omitnan'), [], 1), 'omitnan');
end
