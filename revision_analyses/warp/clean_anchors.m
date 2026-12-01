function [A, info] = clean_anchors(A, T, isNoiseTrial, opts)
%CLEAN_ANCHORS Remove onsets that are inconsistent with the rest of the run
% or with the motif's other onsets.
%   A             nM x nA onsets (ms, NaN = not available)
%   T             1 x nA template onsets (ms)
%   isNoiseTrial  1 x nM logical
%   opts.maxResidMs (10), opts.modeGateK (4)
%
%   1. Run-level check: for each onset, the deviation from the template is
%      compared with its distribution over no-noise motifs. Onsets further
%      than max(maxResidMs, modeGateK * robust SD) from the median are
%      removed. This catches detections that land on a different element of
%      the syllable (e.g. a later note when an intro note is quiet or absent),
%      even when several onsets of the same motif are affected, which the
%      per-motif fit below cannot do.
%   2. Per-motif check: with at least 3 onsets, the onset furthest from the
%      motif's linear fit (onsets vs template) is removed while it is more
%      than maxResidMs away.
%   info.nGated (1 x nA), info.gateMs (1 x nA), info.nOutlier (scalar)

    if ~isfield(opts, 'maxResidMs'), opts.maxResidMs = 10; end
    if ~isfield(opts, 'modeGateK'),  opts.modeGateK  = 4;  end
    [nM, nA] = size(A);
    q = ~logical(isNoiseTrial(:)');
    nGated = zeros(1, nA);  gateMs = nan(1, nA);
    for j = 1:nA
        d = A(:, j) - T(j);
        dq = d(q & ~isnan(d)');
        if numel(dq) < 10, continue; end
        md = median(dq);
        s = 1.4826 * median(abs(dq - md));
        gateMs(j) = max(opts.maxResidMs, opts.modeGateK * s);
        bad = abs(d - md) > gateMs(j);
        nGated(j) = sum(bad);
        A(bad, j) = NaN;
    end
    nOutlier = 0;
    for i = 1:nM
        while true
            f = find(~isnan(A(i, :)));
            if numel(f) < 3, break; end
            p = polyfit(T(f), A(i, f), 1);
            r = abs(A(i, f) - polyval(p, T(f)));
            [rMax, kMax] = max(r);
            if rMax <= opts.maxResidMs, break; end
            A(i, f(kMax)) = NaN;
            nOutlier = nOutlier + 1;
        end
    end
    info = struct('nGated', nGated, 'gateMs', gateMs, 'nOutlier', nOutlier);
end
