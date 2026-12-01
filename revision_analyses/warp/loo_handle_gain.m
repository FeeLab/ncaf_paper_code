function [gain, costWith, costWithout] = loo_handle_gain(feat, A, T, q, cand, opts)
%LOO_HANDLE_GAIN Leave-one-out test of each candidate warp handle.
%   For each candidate handle h, the no-noise motifs in which h was found are
%   warped twice with the real warp (anchor_map, with within-motif tempo from
%   estimate_tempo): once with all candidate handles, and once with all
%   candidates except h. The cost is the motif-to-motif variance of the
%   feature (band-averaged spectrogram) over the template stretch between h's
%   neighbouring candidate handles: from song start (0 ms) for the first
%   candidate, and to the snippet end for the last.
%   gain = 1 - costWith/costWithout, so gain > 0 means that warping with h
%   aligns that stretch better than warping without it.
%
%   This tests a handle the way the warp uses it. The warp stretches between
%   handles; it does not shift whole syllables. A rigid shift of a long
%   syllable by its offset deviation misaligns the syllable's start even when
%   the offset is accurate.
%
%   feat   nB x nT x nM feature (1 ms columns; column c = c-1 ms)
%   A      nM x nH handle times (ms, NaN = not available), already cleaned
%   T      1 x nH template handle times (ms), increasing over the candidates
%   q      1 x nM logical, no-noise motifs
%   cand   1 x nH logical, candidate handles (valid, outside the noise bursts)
%   opts   passed to estimate_tempo (tempoRange)
%   gain, costWith, costWithout   1 x nH (NaN for non-candidates, or when
%                                 fewer than 10 no-noise motifs have h)

    nT = size(feat, 2);
    nH = numel(T);
    q = logical(q(:)');
    cand = logical(cand(:)');
    gain = nan(1, nH);  costWith = nan(1, nH);  costWithout = nan(1, nH);
    ci = find(cand);
    for k = 1:numel(ci)
        h = ci(k);
        idx = find(q & ~isnan(A(:, h))');
        if numel(idx) < 10, continue; end
        if k == 1, t0 = 0; else, t0 = T(ci(k-1)); end
        if k == numel(ci), t1 = nT - 1; else, t1 = T(ci(k+1)); end
        cols = max(0, round(t0)):min(nT - 1, round(t1));      % template ms
        others = ci(ci ~= h);
        costWith(h)    = warped_var(feat, idx, cols, A(idx, ci), T(ci), opts);
        costWithout(h) = warped_var(feat, idx, cols, A(idx, others), T(others), opts);
        gain(h) = 1 - costWith(h) / costWithout(h);
    end
end

function c = warped_var(feat, idx, cols, Ah, Th, opts)
% Motif-to-motif variance over template columns cols after warping each
% motif with handles Ah (rows = motifs idx) onto template handles Th.
    [nB, nT, ~] = size(feat);
    n = numel(idx);
    if isempty(Th)
        tempo = ones(1, n);
    else
        TP = estimate_tempo(Ah, Th, opts);
        tempo = TP.tempo;
    end
    X = nan(nB, numel(cols), n);
    for r = 1:n
        if isempty(Th)
            src = cols;
        else
            src = anchor_map(cols, Ah(r, :), Th, tempo(r), true);   % template ms -> motif ms
        end
        v = src >= 0 & src <= nT - 1;
        if ~any(v), continue; end
        F = double(feat(:, :, idx(r)));
        X(:, v, r) = interp1(0:nT-1, F', src(v), 'linear')';
    end
    vr = var(X, 0, 3);              % NaN where any motif lacks the column
    m = isnan(vr);
    if any(m(:))                    % recompute those columns over the motifs that have them
        for b = 1:nB
            for c0 = find(m(b, :))
                x = squeeze(X(b, c0, :));  x = x(~isnan(x));
                if numel(x) > 1, vr(b, c0) = var(x); end
            end
        end
    end
    c = mean(vr(~isnan(vr)));
end
