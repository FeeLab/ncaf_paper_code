function [W, nIn, nOut] = warp_anchor_spikes(sig, anchors, tmpl, tempo, np_fs)
%WARP_ANCHOR_SPIKES Warp a sparse unit signal onto the template (cf. warp_spikes).
%   Works directly on the spike indices of the ndSparse array, so no full
%   nT x nM x nU logical array is built. Each spike at row r of motif m
%   (time r/np_fs s, the warp_spikes convention) is moved to
%   round(anchor_map(r/np_fs*1000, anchors(m,:), tmpl, tempo(m))*np_fs/1000).
%   Spikes mapped outside 1..nT are dropped. Spikes landing in the same bin
%   merge (logical signal), as in warp_spikes.
%
%   sig      ndSparse nT x nM x nU logical, unwarped
%   anchors  nM x nA syllable onsets per motif (ms, NaN = not available)
%   tmpl     1 x nA template onsets (ms)
%   tempo    1 x nM motif tempo (motif ms per template ms)
%   W        ndSparse nT x nM x nU logical, warped
%   nIn/nOut spike counts before/after

    sz = size(sig);
    if numel(sz) < 3, sz(3) = 1; end
    nT = sz(1); nM = sz(2); nU = sz(3);
    assert(size(anchors, 1) == nM && numel(tempo) == nM, ...
        'warp_anchor_spikes: one anchor row and one tempo per motif');

    S2 = sparse2d(sig);
    assert(numel(S2) == nT*nM*nU, 'warp_anchor_spikes: unexpected ndSparse storage');
    S2 = reshape(S2, nT*nM, nU);   % trailing singleton dims (e.g. one unit) are not stored
    [row, u] = find(S2);
    clear S2
    nIn = numel(row);
    if nIn == 0
        W = ndSparse(sparse(nT*nM, nU) > 0, [nT nM nU]);
        nOut = 0;
        return
    end

    t = mod(row - 1, nT) + 1;
    m = (row - t)/nT + 1;
    clear row
    [m, ord] = sort(m);
    t = t(ord); u = u(ord);

    tNew = nan(size(t));
    bounds = [0; find(diff(m)); numel(m)];
    for g = 1:numel(bounds) - 1
        idx = bounds(g)+1:bounds(g+1);
        k = m(idx(1));
        ms = t(idx)/np_fs*1000;
        tNew(idx) = round(anchor_map(ms, anchors(k, :), tmpl, tempo(k))*np_fs/1000);
    end
    v = tNew >= 1 & tNew <= nT;
    W2 = sparse((m(v) - 1)*nT + tNew(v), u(v), 1, nT*nM, nU) > 0;
    nOut = nnz(W2);
    W = ndSparse(W2, [nT nM nU]);
end
