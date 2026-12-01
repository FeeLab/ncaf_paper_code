function seg = segment_mean_profile(L, opts)
%SEGMENT_MEAN_PROFILE Gap-first syllable segmentation of a mean loudness profile.
%
%   seg = segment_mean_profile(L, opts)
%
%   L     nT x 1 mean loudness profile (summed log power, 1 ms columns), here
%         the mean over no-noise motifs.
%   opts  gapDepth (0.6), gapEdgeFrac (0.5), minSylHeightFrac (0.1),
%         minSylMs (8)
%
%   1. Silence floor lo = 2nd percentile of L, and hi = 98th percentile.
%   2. Gap candidates: every local minimum of L, plus the first/last column
%      if L is falling into it (leading/trailing silence).
%   3. A minimum at value m is a gap if
%        (ref - m)/(ref - lo) >= gapDepth   and   ref - lo >= minSylHeightFrac*(hi - lo)
%      where ref is the lower of the two bounding maxima (its prominence
%      reference). For the end columns, ref is the single neighbouring
%      maximum. So loudness must fall most of the way from the neighbouring
%      syllables down to silence, and dips within a syllable (amplitude or
%      frequency modulation) are not gaps.
%   4. Gap extent: the contiguous columns around the minimum with
%      L <= m + gapEdgeFrac*(ref - m). Overlapping gaps are merged.
%   5. Syllables are the stretches between consecutive gaps. Onset = column
%      after the preceding gap; offset = column before the next gap. A loud
%      stretch shorter than minSylMs is not a syllable: its two bounding gaps
%      are merged. A stretch before the first gap has no observable onset and
%      is not used.
%
%   seg.sylOn, seg.sylOff   1 x nSyl syllable onsets/offsets (0-based ms)
%   seg.gapMin              1 x nSyl column (1-based) of the minimum of the
%                           gap preceding each syllable
%   seg.gapLevel            1 x nSyl L at that minimum
%   seg.gaps                nGap x 4 [start end minIdx depth] (1-based columns)
%   seg.lo, seg.hi          floor / ceiling levels

    if nargin < 2, opts = struct(); end
    def = struct('gapDepth', 0.6, 'gapEdgeFrac', 0.5, 'minSylHeightFrac', 0.1, 'minSylMs', 8);
    fn = fieldnames(def);
    for k = 1:numel(fn)
        if ~isfield(opts, fn{k}), opts.(fn{k}) = def.(fn{k}); end
    end

    L = L(:);
    n = numel(L);
    lo = prctile(L, 2);
    hi = prctile(L, 98);

    %% candidate minima (plateau-safe: first column of a flat bottom)
    cand = [];
    if L(1) < L(2), cand(end+1) = 1; end
    for i = 2:n-1
        if L(i) < L(i-1) && L(i) <= L(i+1)
            cand(end+1) = i; %#ok<AGROW>
        end
    end
    if L(n) < L(n-1), cand(end+1) = n; end

    %% significant peaks: local maxima at least minH above the floor
    minH = opts.minSylHeightFrac*(hi - lo);
    isPk = false(n, 1);
    for j = 2:n-1
        isPk(j) = L(j) > L(j-1) && L(j) >= L(j+1) && (L(j) - lo) >= minH;
    end
    pk = find(isPk);

    %% depth (prominence relative to silence) and extent of each candidate
    G = zeros(0, 4);
    for i = cand
        m = L(i);
        % prominence reference: highest point on each side before L drops below m
        jl = find(L(1:i-1) < m, 1, 'last');
        if isempty(jl), jl = 1; end
        jr = find(L(i+1:end) < m, 1, 'first');
        if isempty(jr), jr = n; else, jr = i + jr; end
        if i == 1,  leftRef = Inf;  else, leftRef  = max(L(jl:i)); end
        if i == n,  rightRef = Inf; else, rightRef = max(L(i:jr)); end
        % a side with no syllable (only silence up to the snippet edge) does
        % not bound the gap: use the other side
        if leftRef - lo < minH,  leftRef = Inf;  end
        if rightRef - lo < minH, rightRef = Inf; end
        ref = min(leftRef, rightRef);
        if ~isfinite(ref) || (ref - lo) < minH, continue; end
        depth = (ref - m)/(ref - lo);
        if depth < opts.gapDepth, continue; end
        % extent: bounded by, and scaled to, the nearest significant peaks
        pl = pk(find(pk < i, 1, 'last'));
        pr = pk(find(pk > i, 1, 'first'));
        refNear = min([L(pl); L(pr)]);
        if isempty(refNear), refNear = ref; end
        level = m + opts.gapEdgeFrac*(refNear - m);
        bl = 1; if ~isempty(pl), bl = pl + 1; end
        br = n; if ~isempty(pr), br = pr - 1; end
        g0 = i; while g0 > bl && L(g0-1) <= level, g0 = g0 - 1; end
        g1 = i; while g1 < br && L(g1+1) <= level, g1 = g1 + 1; end
        G(end+1, :) = [g0 g1 i depth]; %#ok<AGROW>
    end
    assert(~isempty(G), 'segment_mean_profile: no gaps found');

    %% merge overlapping / touching gaps (keep the deeper minimum)
    G = sortrows(G, 1);
    G = merge_gaps(G);

    %% loud stretches shorter than minSylMs are not syllables
    changed = true;
    while changed && size(G, 1) > 1
        changed = false;
        len = G(2:end, 1) - G(1:end-1, 2) - 1;          % stretch between gap k and k+1
        [mn, k] = min(len);
        if mn < opts.minSylMs
            G(k, :) = [G(k, 1), G(k+1, 2), pick_min(G(k, :), G(k+1, :), L)];
            G(k+1, :) = [];
            changed = true;
        end
    end

    %% syllables between consecutive gaps (and after the last gap)
    on = []; off = []; gm = [];
    for k = 1:size(G, 1)
        s = G(k, 2) + 1;
        if s > n, continue; end
        if k < size(G, 1), e = G(k+1, 1) - 1; else, e = n; end
        if e - s + 1 < opts.minSylMs, continue; end     % e.g. tail after trailing silence
        on(end+1) = s; off(end+1) = e; gm(end+1) = G(k, 3); %#ok<AGROW>
    end
    assert(~isempty(on), 'segment_mean_profile: no syllables between gaps');

    seg = struct('sylOn', on - 1, 'sylOff', off - 1, 'gapMin', gm, 'gapLevel', L(gm)', ...
                 'gaps', G, 'lo', lo, 'hi', hi, 'opts', opts);
end

function G = merge_gaps(G)
    k = 1;
    while k < size(G, 1)
        if G(k+1, 1) <= G(k, 2) + 1
            G(k, :) = [G(k, 1), max(G(k, 2), G(k+1, 2)), pick_min(G(k, :), G(k+1, :), []) ];
            G(k+1, :) = [];
        else
            k = k + 1;
        end
    end
end

function v = pick_min(a, b, L)
% [minIdx depth] of whichever gap is deeper
    if isempty(L)
        if a(4) >= b(4), v = a(3:4); else, v = b(3:4); end
    else
        if L(a(3)) <= L(b(3)), v = a(3:4); else, v = b(3:4); end
    end
end
