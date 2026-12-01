function W = warp_anchor_spec(stack, anchors, tmpl, tempo)
%WARP_ANCHOR_SPEC Warp spectrograms onto the template (cf. warpToTemplate).
%   stack    nF x nT x nM spectrograms, 1 ms columns (column c = c-1 ms)
%   anchors  nM x nA syllable onsets per motif (ms, NaN = not available)
%   tmpl     1 x nA template onsets (ms)
%   tempo    1 x nM motif tempo (motif ms per template ms)
%   W        nF x nT x nM warped spectrograms. Template columns that map
%            outside the snippet are 0, as in warpToTemplate.

    [nF, nT, nM] = size(stack);
    W = zeros(nF, nT, nM, 'like', stack);
    c = 0:nT-1;
    for i = 1:nM
        src = anchor_map(c, anchors(i, :), tmpl, tempo(i), true) + 1;   % inverse map, 1-based column
        v = src >= 1 & src <= nT;
        Wi = zeros(nF, nT, 'like', stack);
        Wi(:, v) = interp1(1:nT, stack(:, :, i)', src(v), 'linear')';
        W(:, :, i) = Wi;
    end
end
