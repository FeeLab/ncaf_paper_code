function info = warp_presorted_run(run_name, alignedFile, catgtPath, outFile, qcDir, qcUnit, opts)
%WARP_PRESORTED_RUN Time-warp one presorted run with syllable ONSET and
% OFFSET handles, keeping every motif.
%
%   Inputs come only from the presorted <run>_aligned.mat (motif onsets,
%   noise labels, trigger times, unit signal) plus the nidq audio in
%   catgtPath. The spikes are not re-extracted. Steps:
%     1. spectrogram_highres at the aligned songTonset, for ALL motifs
%        (no motif is dropped)
%     2. find_noise_edges, which gives per-trial burst onsets/offsets
%     3. find_edge_handles: the syllables come from segmenting the mean
%        no-noise loudness profile. Each syllable ONSET and OFFSET gets a
%        tuned signal and threshold; handles inside noise bursts or that do
%        not improve the warp (leave-one-out test) are not used, for any
%        motif. It also gives a tempo per motif from its own handles only
%        (tempo 1 if it has no usable estimate).
%     4. anchor_map: linear between found handles; after the last found handle
%        (final segment) and before a missing first handle, stretched at the
%        motif tempo; before the first handle, shifted. Applied to spectrograms
%        (warp_anchor_spec), spikes (warp_anchor_spikes), and trigger and
%        noise times (warp_event_times).
%
%   The saved file follows the presorted convention: unitSigSparse holds the
%   WARPED signal. It has the same motifs, in the same order, as the
%   aligned file.

    if nargin < 7, opts = struct(); end
    if ~isfield(opts, 'noiseW'), opts.noiseW = 0.05; end
    if ~isfield(opts, 'edges'),  opts.edges  = struct(); end   % passed to find_edge_handles
    if ~exist(qcDir, 'dir'), mkdir(qcDir); end

    tStart = tic;
    info = struct('run_name', run_name, 'ok', false);

    %% ---- load presorted aligned file --------------------------------------
    fprintf('[%s] loading %s\n', run_name, alignedFile);
    S = load(alignedFile);
    req = {'songTonset', 'songLength', 'trigTcorr', 'trigDelay', 'isNoise', ...
           'unitSigSparse', 'unitNum', 'np_fs', 'daq_fs', 'cW'};
    miss = req(~isfield(S, req));
    assert(isempty(miss), 'missing variables in aligned file: %s', strjoin(miss, ', '));

    songTonset     = S.songTonset(:)';
    trigTcorrU     = S.trigTcorr(:)';
    isNoiseAligned = logical(S.isNoise(:)');
    np_fs          = S.np_fs;
    nMotif         = numel(songTonset);
    sz             = size(S.unitSigSparse);
    if numel(sz) < 3, sz(3) = 1; end
    nU = sz(3);
    assert(sz(2) == nMotif, 'unitSigSparse has %d motifs, songTonset has %d', sz(2), nMotif);
    assert(numel(isNoiseAligned) == nMotif && numel(trigTcorrU) == nMotif, ...
        'isNoise / trigTcorr length does not match songTonset');
    assert(nU == numel(S.unitNum), 'unitSigSparse units ~= numel(unitNum)');
    info.nAligned = nMotif;
    info.nUnits   = nU;

    %% ---- 1. audio + spectrograms (all motifs) ------------------------------
    fprintf('[%s] loading nidq audio from %s\n', run_name, catgtPath);
    [audio, ~, ~, daq_fs] = load_nidaq(catgtPath);
    assert(abs(daq_fs - S.daq_fs) < 1, 'daq_fs mismatch: nidq %g vs aligned %g', daq_fs, S.daq_fs);
    assert(max(songTonset) + S.songLength + 0.01 < numel(audio)/daq_fs, ...
        'songTonset runs past the end of the nidq audio. Wrong catgt folder?');
    upStack = spectrogram_highres(audio, songTonset, daq_fs, S.songLength);
    acq = acquisition_info(catgtPath);
    info.trigMode = acq.trigMode;

    %% ---- 2. noise-burst edges -----------------------------------------------
    noiseOnMs = nan(1, nMotif); noiseOffMs = nan(1, nMotif);
    isNoiseOut = false(1, nMotif);
    if any(isNoiseAligned)
        [nI, nF, isNoiseOut] = find_noise_edges(audio, songTonset, S.trigDelay, daq_fs, isNoiseAligned);
        isNoiseOut = logical(isNoiseOut(:)');
        nzAll = find(isNoiseOut);           % nI(k) belongs to motif nzAll(k)
        assert(numel(nI) == numel(nzAll), 'noiseI does not line up with isNoise');
        noiseOnMs(nzAll)  = nI*1000;
        noiseOffMs(nzAll) = nF*1000;
    end
    clear audio

    %% ---- 3. onset + offset handles + tempo ---------------------------------
    % trigger times (median shifted to trigDelay, see step 4c) for the noise-overlap test
    trigOffset = S.trigDelay - median(trigTcorrU, 'omitnan');
    E = find_edge_handles(upStack, isNoiseAligned, noiseOnMs, noiseOffMs, songTonset, opts.edges, ...
        1000*(trigTcorrU + trigOffset));
    anchors = E.anchors;
    tmpl    = E.tmplAnchors;
    tempo   = E.tempo;
    q = ~isNoiseAligned;
    info.nKept               = nMotif;
    info.nKeptSilence        = sum(q);
    info.nKeptNoise          = sum(~q);
    info.nSyl                = E.Nsyl;
    info.nHandles            = E.nHandles;             % onsets + observable offsets
    info.nAnchorsUsed        = numel(E.tmplAnchors);   % handles used
    info.handleLabels        = strjoin(E.handleLabel, '/');
    info.handlesUsed         = strjoin(E.handleLabel(E.anchorUsed), '/');
    info.noiseOverlapPct     = strjoin(arrayfun(@(v) sprintf('%.0f', 100*v), E.noiseOverlap, 'UniformOutput', false), '/');
    info.costGainPct         = strjoin(arrayfun(@(v) sprintf('%.0f', v), 100*(1 - E.costChosen./E.costNoShift), 'UniformOutput', false), '/');  % rigid-shift gain (reference only)
    info.warpGainPct         = strjoin(arrayfun(@(v) sprintf('%.1f', v), 100*E.warpGain, 'UniformOutput', false), '/');               % leave-one-out warp gain (decides use)
    info.handlesUsedRigid    = strjoin(E.handleLabel(E.anchorReliableRigid & E.handleValid & E.noiseOverlap <= E.opts.maxNoiseOverlapFrac), '/');  % what the rigid-shift rule would use
    info.sylPresentPct       = strjoin(arrayfun(@(v) sprintf('%.0f', v), 100*mean(E.sylPresent(q, :), 1), 'UniformOutput', false), '/');
    info.burstDurMs          = E.burstDurMs;
    info.nGatedOnsets        = sum(E.nGatedOnsets);    % handles off their run-wide deviation mode
    info.nOrderRemoved       = E.nOrderRemoved;        % handles removed to keep each motif's handles increasing
    info.lockedOnsets        = strjoin(arrayfun(@(v) sprintf('%d', v), E.anchorLocked, 'UniformOutput', false), '/');
    info.nAllOnsetsSilence   = sum(E.nFound(q) == numel(E.tmplAnchors));
    info.nAllOnsetsNoise     = sum(E.nFound(~q) == numel(E.tmplAnchors));
    info.nNoOnsets           = sum(E.nFound == 0);
    info.meanOnsetsFound     = mean(E.nFound);
    info.nTempoOwn           = sum(E.tempoSource == 1);
    info.nTempoDefault       = sum(E.tempoSource == 3);   % < 2 onsets or slope outside tempoRange: tempo 1
    info.tempoMedian         = median(tempo);
    info.tempoIQR            = iqr(tempo);
    info.nOutlierOnsets      = E.nOutlierOnsets;
    info.onsetSignals        = strjoin(cellfun(@(c) c(1), E.edgeSignal, 'UniformOutput', false), '');  % per handle, e.g. 'bbnbbb'
    info.noiseWinStartMs     = E.noiseWinMs(1);
    info.noiseWinEndMs       = E.noiseWinMs(2);
    fprintf(['[%s] %d syllables, %d of %d handles used (%s; noise overlap %s%%; leave-one-out warp gain %s%%; syllables present in %s%% of no-noise motifs); ' ...
        'all anchors found in %d/%d no-noise and %d/%d noise motifs; tempo 1 (no own estimate) in %d motifs; noise window %.0f-%.0f ms, burst %d ms\n'], ...
        run_name, E.Nsyl, info.nAnchorsUsed, E.nHandles, info.handlesUsed, info.noiseOverlapPct, info.warpGainPct, info.sylPresentPct, ...
        info.nAllOnsetsSilence, sum(q), info.nAllOnsetsNoise, sum(~q), ...
        info.nTempoDefault, E.noiseWinMs(1), E.noiseWinMs(2), round(E.burstDurMs));

    %% ---- 4a. warp spectrograms ---------------------------------------------
    unwarpedTemplate = mean(upStack, 3);
    specWarp = warp_anchor_spec(upStack, anchors, tmpl, tempo);
    % per-motif loudness (summed log power) for QC
    loudU = reshape(sum(upStack, 1), size(upStack, 2), nMotif);
    loudW = reshape(sum(specWarp, 1), size(specWarp, 2), nMotif);
    info.loudSDUnwarped = mean(std(loudU(:, q), 0, 2));   % across-motif SD, no-noise trials
    info.loudSDWarped   = mean(std(loudW(:, q), 0, 2));
    clear upStack

    %% ---- 4b. warp spikes ---------------------------------------------------
    fprintf('[%s] warping %d units x %d motifs\n', run_name, nU, nMotif);
    sig = S.unitSigSparse;
    S = rmfield(S, 'unitSigSparse');
    [unitSigSparse, nSpkU, nSpkW] = warp_anchor_spikes(sig, anchors, tmpl, tempo, np_fs);
    info.spikesRetained = nSpkW/max(1, nSpkU);

    %% ---- 4c. map trigger and noise times into warped time ------------------
    % trigDelay (used by fig1 for the contingent window) is the reference.
    % trigTcorr is shifted so its median equals trigDelay before warping, which
    % keeps each motif's jitter. In most runs the shift is < 0.5 ms. In 10872
    % the aligned trigTcorr sits a constant ~83 ms before trigDelay; the noise
    % onsets (~21 ms after trigDelay) confirm that trigDelay is correct.
    if abs(trigOffset) > 0.002
        warning('[%s] median trigTcorr differs from trigDelay by %.1f ms; trigTcorr shifted to trigDelay before warping', ...
            run_name, 1000*trigOffset);
    end
    trigTcorrW = warp_event_times(trigTcorrU + trigOffset, anchors, tmpl, tempo);
    trigDelayW = median(trigTcorrW, 'omitnan');
    info.trigOffsetMs = 1000*trigOffset;
    nz = find(isNoiseOut);
    noiseIU = noiseOnMs(nz)'/1000;
    noiseFU = noiseOffMs(nz)'/1000;
    noiseIW = warp_event_times(noiseIU, anchors(nz, :), tmpl, tempo(nz));
    noiseFW = warp_event_times(noiseFU, anchors(nz, :), tmpl, tempo(nz));

    info.trigDelayUnwarped    = S.trigDelay;
    info.trigDelayWarped      = trigDelayW;
    info.trigShiftMedianMs    = median(trigTcorrW - (trigTcorrU + trigOffset), 'omitnan')*1000;   % shift due to warping
    info.trigJitterUnwarpedMs = iqr(trigTcorrU)*1000;   % IQR is unaffected by the offset
    info.trigJitterWarpedMs   = iqr(trigTcorrW)*1000;
    info.nNoiseDetected       = numel(nz);

    %% ---- assemble output ---------------------------------------------------
    out = struct();
    out.run_name        = run_name;
    out.songTonset      = songTonset;
    out.songLength      = S.songLength;
    out.trigTcorr       = trigTcorrW;
    out.trigDelay       = trigDelayW;
    out.cW              = S.cW;
    out.daq_fs          = S.daq_fs;
    out.np_fs           = np_fs;
    out.unitNum         = S.unitNum;
    out.unitSigSparse   = unitSigSparse;          % WARPED signal
    out.isNoise         = isNoiseOut;             % noise trials with a detected burst
    out.noiseI          = noiseIW;
    out.noiseF          = noiseFW;
    out.noiseW          = opts.noiseW;
    out.aTemplate       = mean(specWarp, 3);
    out.silenceTemplate = mean(specWarp(:, :, ~isNoiseOut), 3);
    out.noiseTemplate   = mean(specWarp(:, :, isNoiseOut), 3);
    clear specWarp
    carry = {'lmanNum', 'lmanSingleUnit', 'lmanUnits', 'rp_violation', 'unitCOM', 'padIndices'};
    for k = 1:numel(carry)
        if isfield(S, carry{k}), out.(carry{k}) = S.(carry{k}); end
    end
    % provenance
    out.alignedIdx          = 1:nMotif;           % every aligned motif, same order
    out.isNoiseAligned      = isNoiseAligned;
    out.warpAnchors         = anchors;            % nMotif x nUsed handle times used (onsets and offsets, template order), ms (NaN = not available)
    out.warpTemplateAnchors = tmpl;               % 1 x nUsed template times of the handles used, ms
    out.warpAnchorsAll      = E.anchorsAll;       % nMotif x nHandles times of all handles, incl. dropped ones, ms
    out.warpTemplateAnchorsAll = E.tmplAnchorsAll;% 1 x nHandles template times of all handles (NaN = not valid), ms
    out.warpHandleSyl       = E.handleSyl;        % 1 x nHandles syllable of each handle
    out.warpHandleType      = E.handleType;       % 1 x nHandles: 1 onset, 2 offset
    out.warpHandleLabel     = E.handleLabel;      % 1 x nHandles, e.g. {'on1','off1',...}
    out.warpHandleUsedType  = E.handleType(E.anchorUsed);   % type of each column of warpAnchors
    out.warpAnchorUsed      = E.anchorUsed;       % 1 x nHandles: handle used (improves/keeps alignment and reliably outside noise)
    out.warpNoiseOverlap    = E.noiseOverlap;     % 1 x nHandles: fraction falling inside noise bursts +/- guard
    out.warpAnchorReliable  = E.anchorReliable;   % 1 x nHandles: passes the leave-one-out warp test, or already aligned
    out.warpLooGain         = E.warpGain;         % 1 x nHandles: 1 - var(with)/var(without), leave-one-out warp test (NaN = not a candidate)
    out.warpAnchorReliableRigid = E.anchorReliableRigid;  % 1 x nHandles: old rigid-shift rule, for reference
    out.warpAnchorLocked    = E.anchorLocked;     % 1 x nHandles: already aligned in unwarped time (robust SD <= lockedSdMs)
    out.sylTemplateOnsetsAll  = E.tmplAnchorsAll(E.handleType == 1);   % 1 x nSyl template onsets, ms
    out.sylTemplateOffsetsAll = nan(1, E.Nsyl);   % 1 x nSyl template offsets, ms (NaN = no observable/valid offset)
    out.sylTemplateOffsetsAll(E.handleSyl(E.handleType == 2)) = E.tmplAnchorsAll(E.handleType == 2);
    out.warpSylPresent      = E.sylPresent;       % nMotif x nSyl: syllable present (truncated songs lack later ones)
    out.warpTempo           = tempo;              % motif ms per template ms
    out.warpTempoSource     = E.tempoSource;      % 1 own onsets, 3 default tempo 1 (no usable own estimate)
    out.warpOnsetsFound     = E.nFound;           % handles found per motif
    out.noiseWindowMs       = E.noiseWinMs;
    out.trigTcorrUnwarped   = trigTcorrU;         % as in the aligned file (not offset-corrected)
    out.trigTcorrOffset     = trigOffset;         % s added to trigTcorrUnwarped before warping
    out.trigDelayUnwarped   = S.trigDelay;
    out.noiseIUnwarped      = noiseIU;
    out.noiseFUnwarped      = noiseFU;
    out.unwarpedTemplate    = unwarpedTemplate;
    out.warpInfo = struct('created', char(datetime('now')), 'alignedFile', alignedFile, ...
        'catgtPath', catgtPath, ...
        'procedure', 'onset+offset-anchored warp with tempo extrapolation, leave-one-out handle test, all motifs kept (revision_analyses/warp/warp_presorted_run.m)', ...
        'nAligned', nMotif, 'nKept', nMotif, 'nSyl', E.Nsyl, 'trigMode', acq.trigMode, 'nFiles', acq.nFiles, ...
        'edgeOpts', E.opts, 'edgeThresh', E.edgeThresh, 'tune', E.tune, ...
        'edgeSignal', {E.edgeSignal}, 'edgeBandHz', E.edgeBandHz, 'handleLabel', {E.handleLabel}, ...
        'sylOnMean', E.sylOnMean, 'sylOffMean', E.sylOffMean, 'nOutlierOnsets', E.nOutlierOnsets, ...
        'spikesRetained', info.spikesRetained);

    out.warpInfo.timeAxisLabel = acq.timeAxisLabel;

    %% ---- QC figure ----------------------------------------------------------
    qU = find(out.unitNum == qcUnit, 1);
    try
        plot_qc(run_name, qcUnit, qU, sig, unitSigSparse, unwarpedTemplate, loudU, loudW, out, np_fs, E, ...
            fullfile(qcDir, [run_name '_warp_qc.png']));
    catch ME
        warning('[%s] QC figure failed: %s', run_name, ME.message);
    end
    clear sig

    %% ---- save (write to temp, then move into place) ------------------------
    w = whos('out');
    if w.bytes > 1.8e9, ver = '-v7.3'; else, ver = '-v7'; end
    tmpFile = [outFile(1:end-4) '_tmp.mat'];
    save(tmpFile, '-struct', 'out', ver);
    movefile(tmpFile, outFile, 'f');
    fprintf('[%s] saved %s (%s)\n', run_name, outFile, ver);

    info.ok = true;
    info.minutes = toc(tStart)/60;
end

function plot_qc(run_name, qcUnit, qU, sigU, sigW, unwarpedTemplate, loudU, loudW, out, np_fs, E, pngFile)
    fig = figure('Visible', 'off', 'Position', [50 50 1100 1750]);
    tl = tiledlayout(fig, 7, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('%s  (unit %d; all %d motifs: %d no-noise + %d noise; %d onset/offset handles)', ...
        run_name, qcUnit, numel(out.songTonset), sum(~out.isNoiseAligned), sum(out.isNoiseAligned), ...
        numel(out.warpTemplateAnchors)), 'Interpreter', 'none');
    tms = 0:size(out.aTemplate, 2)-1;
    nw = out.noiseWindowMs;
    T = out.warpTemplateAnchors;
    qn = ~out.isNoiseAligned;

    %% row 1: mean spectrograms
    ax = nexttile(tl, 1);
    imagesc(ax, tms, [8000 500], unwarpedTemplate); set(ax, 'YDir', 'normal');
    xline(ax, T, ':w');
    if all(~isnan(nw)), xline(ax, nw, '-m'); end
    title(ax, 'unwarped mean (all motifs); white = template handles, magenta = noise window');
    ylabel(ax, 'Hz');
    ax = nexttile(tl, 2);
    imagesc(ax, tms, [8000 500], out.silenceTemplate); set(ax, 'YDir', 'normal');
    xline(ax, T, ':w');
    xline(ax, 1000*[out.trigDelay-out.cW out.trigDelay], '--r');
    title(ax, 'warped mean, no-noise trials'); colormap(fig, 'parula');

    %% row 2: loudness across the day (all motifs, chronological)
    [~, ord] = sort(out.songTonset);
    hrs = (out.songTonset(ord) - out.songTonset(ord(1)))/3600;
    nK = numel(ord);
    cl = prctile([loudU(:); loudW(:)], [1 99.5]);
    yt = unique(round(linspace(1, nK, 7)));
    sdU = mean(std(loudU(:, qn), 0, 2));
    sdW = mean(std(loudW(:, qn), 0, 2));
    L = {loudU, loudW};
    ttl = {sprintf('unwarped loudness across the day (no-noise across-motif SD %.2f)', sdU), ...
           sprintf('warped loudness across the day (no-noise across-motif SD %.2f)', sdW)};
    for k = 1:2
        ax = nexttile(tl, 2+k);
        imagesc(ax, tms, 1:nK, L{k}(:, ord)');
        clim(ax, cl);
        xline(ax, T, ':w');
        yticks(ax, yt); yticklabels(ax, arrayfun(@(h) sprintf('%.1f h', h), hrs(yt), 'UniformOutput', false));
        ylabel(ax, out.warpInfo.timeAxisLabel); title(ax, ttl{k});
    end
    cb = colorbar(ax); cb.Label.String = 'summed log power';

    %% row 3: mean loudness profile in 5 equal-count blocks across the day (no-noise trials)
    nB = 5;
    ordQ = ord(qn(ord));
    bEdges = round(linspace(0, numel(ordQ), nB+1));
    cols = cool(nB);
    axs = gobjects(1, 2);
    for k = 1:2
        ax = nexttile(tl, 4+k); axs(k) = ax; hold(ax, 'on');
        lbl = cell(1, nB);
        for b = 1:nB
            idx = ordQ(bEdges(b)+1:bEdges(b+1));
            if isempty(idx), continue; end
            plot(ax, tms, mean(L{k}(:, idx), 2), 'Color', cols(b, :));
            h = (out.songTonset(idx([1 end])) - out.songTonset(ord(1)))/3600;
            lbl{b} = sprintf('%.1f-%.1f h', h(1), h(2));
        end
        xline(ax, T, ':k');
        if k == 1, td = out.trigDelayUnwarped; else, td = out.trigDelay; end
        xline(ax, 1000*[td-out.cW td], '--r');
        xlim(ax, [0 tms(end)]); ylabel(ax, 'mean summed log power');
        if k == 1
            title(ax, 'unwarped loudness profile by block of day (no-noise)');
            legend(ax, lbl(~cellfun(@isempty, lbl)), 'Box', 'off', 'Location', 'northeast');
        else
            title(ax, 'warped loudness profile by block of day (no-noise)');
        end
    end
    linkaxes(axs, 'y');

    %% rows 4-5: target-unit rasters and PSTH
    if ~isempty(qU)
        XU = logical(full(sigU(:, :, qU)));
        XW = logical(full(sigW(:, :, qU)));
        tsp = (0:size(XU, 1)-1)/np_fs*1000;
        for k = 1:2
            ax = nexttile(tl, 6+k);
            if k == 1, X = XU; ttlR = 'unwarped raster'; td = out.trigDelayUnwarped;
            else,      X = XW; ttlR = 'warped raster';   td = out.trigDelay; end
            [ti, mi] = find(X);
            plot(ax, tsp(ti), mi, '.k', 'MarkerSize', 1);
            xline(ax, 1000*[td-out.cW td], '--r'); axis(ax, 'tight'); ylim(ax, [0 size(X, 2)+1]);
            set(ax, 'YDir', 'reverse'); title(ax, ttlR); ylabel(ax, 'motif');
        end
        g = gausswin(round(0.002*np_fs)*2+1); g = g/sum(g);
        psthU = conv(mean(XU, 2), g, 'same')*np_fs;
        psthW = conv(mean(XW, 2), g, 'same')*np_fs;
        ax = nexttile(tl, 9, [1 2]);
        plot(ax, tsp, psthU, 'Color', [0.6 0.6 0.6]); hold(ax, 'on');
        plot(ax, tsp, psthW, 'k');
        xline(ax, 1000*[out.trigDelay-out.cW out.trigDelay], '--r');
        legend(ax, {'unwarped', 'warped'}, 'Box', 'off'); ylabel(ax, 'rate (Hz)'); xlim(ax, [0 tsp(end)]);
        title(ax, sprintf('unit %d PSTH  var ratio warped/unwarped = %.2f', qcUnit, var(psthW)/var(psthU)));
    end

    %% row 6: trigger jitter and onset deviations
    ax = nexttile(tl, 11);
    histogram(ax, 1000*(out.trigTcorrUnwarped + out.trigTcorrOffset - out.trigDelayUnwarped), 50, 'FaceColor', [0.6 0.6 0.6]); hold(ax, 'on');
    histogram(ax, 1000*(out.trigTcorr - out.trigDelay), 50, 'FaceColor', 'k');
    xlabel(ax, 'trigger time - trigDelay (ms)'); legend(ax, {'unwarped', 'warped'}, 'Box', 'off');
    title(ax, sprintf('trigger jitter (trigTcorr offset %.1f ms)', 1000*out.trigTcorrOffset));
    ax = nexttile(tl, 12);
    dev = out.warpAnchors - T;
    histogram(ax, reshape(dev(qn, :), [], 1), -25:25, 'FaceColor', [0.2 0.4 0.8]); hold(ax, 'on');
    histogram(ax, reshape(dev(~qn, :), [], 1), -25:25, 'FaceColor', [0.85 0.3 0.1]);
    xlabel(ax, 'handle - template handle (ms)'); legend(ax, {'no-noise', 'noise'}, 'Box', 'off');
    title(ax, sprintf('%d of %d handles used (%s); %d gated + %d outlier + %d order-conflict removed', ...
        numel(E.tmplAnchors), E.nHandles, strjoin(E.handleLabel(E.anchorUsed), '/'), sum(E.nGatedOnsets), E.nOutlierOnsets, E.nOrderRemoved));

    %% row 7: tempo across the day and onsets found per motif
    ax = nexttile(tl, 13); hold(ax, 'on');
    hAll = (out.songTonset - out.songTonset(ord(1)))/3600;
    srcCol = [0 0 0; 0.95 0.55 0.1; 0.85 0.1 0.1];
    srcLbl = {'own handles', '', 'default (1): no usable own estimate'};
    shown = false(1, 3);
    for sIdx = 1:3
        m = out.warpTempoSource == sIdx;
        if any(m)
            scatter(ax, hAll(m), out.warpTempo(m), 4, srcCol(sIdx, :), 'filled');
            shown(sIdx) = true;
        end
    end
    yline(ax, 1, ':k');
    xlabel(ax, out.warpInfo.timeAxisLabel); ylabel(ax, 'tempo (motif / template)');
    legend(ax, srcLbl(shown), 'Box', 'off', 'Location', 'northeast', 'AutoUpdate', 'off');
    title(ax, sprintf('within-motif tempo (median %.3f; %d motifs at default 1)', ...
        median(out.warpTempo), sum(out.warpTempoSource == 3)));
    ax = nexttile(tl, 14);
    ed = -0.5:1:numel(T)+0.5;
    histogram(ax, out.warpOnsetsFound(qn), ed, 'FaceColor', [0.2 0.4 0.8]); hold(ax, 'on');
    histogram(ax, out.warpOnsetsFound(~qn), ed, 'FaceColor', [0.85 0.3 0.1]);
    xlabel(ax, 'handles found per motif'); ylabel(ax, 'motifs');
    legend(ax, {'no-noise', 'noise'}, 'Box', 'off', 'Location', 'northwest');
    title(ax, 'handle availability');

    exportgraphics(fig, pngFile, 'Resolution', 150);
    close(fig);
end

function acq = acquisition_info(catgtPath)
% Acquisition mode from the CatGT nidq.meta. With triggered recording
% (trigMode=TTL) CatGT concatenates the trigger files and, with
% -zerofillmax=0, removes the time between them, so songTonset is recorded
% time, not clock time. With Timed recording the files are contiguous.
    acq = struct('trigMode', 'unknown', 'nFiles', NaN, 'zerofillmax', NaN, ...
                 'timeAxisLabel', 'time in recording (h from first motif)');
    m = dir(fullfile(catgtPath, '*.nidq.meta'));
    if isempty(m), return; end
    txt = fileread(fullfile(m(1).folder, m(1).name));
    t = regexp(txt, 'trigMode=(\w+)', 'tokens', 'once');
    if ~isempty(t), acq.trigMode = t{1}; end
    g = regexp(txt, 'gtlist=((\{\d+,\d+,\d+\})+)', 'tokens', 'once');
    if ~isempty(g)
        tr = regexp(g{1}, '\{\d+,(\d+),(\d+)\}', 'tokens');
        acq.nFiles = sum(cellfun(@(c) str2double(c{2}) - str2double(c{1}) + 1, tr));
    end
    z = regexp(txt, 'zerofillmax=(\d+)', 'tokens', 'once');
    if ~isempty(z), acq.zerofillmax = str2double(z{1}); end
    if strcmpi(acq.trigMode, 'TTL')
        acq.timeAxisLabel = sprintf('recorded time (h; %d triggered files, gaps removed)', acq.nFiles);
    elseif strcmpi(acq.trigMode, 'Timed')
        acq.timeAxisLabel = 'time of day (h from first motif)';
    end
end
