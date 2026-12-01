function y = anchor_map(x, a, T, s, inverse)
%ANCHOR_MAP Onset-anchored time map of one motif onto the template.
%
%   y = anchor_map(x, a, T, s)          motif time x (ms) -> template time y (ms)
%   x = anchor_map(y, a, T, s, true)    inverse: template time -> motif time
%
%   a  1 x nA syllable onsets of this motif (ms; NaN = onset not available)
%   T  1 x nA template syllable onsets (ms)
%   s  motif tempo: motif ms per template ms (>1 = sung slower)
%
%   Pieces of the map, using only the onsets the motif has:
%     - between consecutive found onsets: linear. A missing onset in between
%       is spanned at the tempo of that stretch of this motif.
%     - after the last found onset (always the final segment of song, plus any
%       missing trailing onsets): stretched at the motif tempo s
%     - before the first found onset: a pure shift if that onset is syllable 1
%       (pre-song silence, as warp_spikes). If syllable 1's onset is missing,
%       stretched at tempo s.
%     - no onsets found: stretched at tempo s about song onset (t = 0), since
%       songTonset is aligned to song onset.
%   The map is continuous and strictly increasing for increasing found onsets
%   and s > 0.

    if nargin < 5, inverse = false; end
    a = a(:)'; T = T(:)';
    f = ~isnan(a);
    lead1 = f(1);
    if inverse
        src = T(f); dst = a(f); k = s;     % dst per src outside the anchors
    else
        src = a(f); dst = T(f); k = 1/s;
    end

    if isempty(src)
        y = x*k;
        return
    end

    y = nan(size(x));
    if numel(src) >= 2
        in = x >= src(1) & x <= src(end);
        y(in) = interp1(src, dst, x(in), 'linear');
    else
        in = x == src(1);
        y(in) = dst(1);
    end
    lo = x < src(1);
    if lead1
        y(lo) = x(lo) - src(1) + dst(1);
    else
        y(lo) = dst(1) + (x(lo) - src(1))*k;
    end
    hi = x > src(end);
    y(hi) = dst(end) + (x(hi) - src(end))*k;
end
