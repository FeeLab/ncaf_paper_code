function tW = warp_event_times(t, anchors, tmpl, tempo)
%WARP_EVENT_TIMES Map per-motif event times onto the warped song axis.
%   Uses the same onset-anchored map (anchor_map) as warp_anchor_spikes and
%   warp_anchor_spec, applied to continuous times such as trigger times and
%   noise onsets.
%
%   t        nE x 1 (or 1 x nE) event times in s relative to songTonset
%            (one event per motif; NaN = no event)
%   anchors  nE x nA syllable onsets of each event's motif (ms, NaN = not available)
%   tmpl     1 x nA template onsets (ms)
%   tempo    nE tempo of each event's motif (motif ms per template ms)
%
%   tW       event times in s on the warped axis, same shape as t
%            (NaN where t is NaN)

    tSize = size(t);
    t = t(:);
    assert(size(anchors, 1) == numel(t) && numel(tempo) == numel(t), ...
        'warp_event_times: need one row of anchors and one tempo per event');

    tW = nan(size(t));
    for i = 1:numel(t)
        if isnan(t(i)), continue; end
        tW(i) = anchor_map(t(i)*1000, anchors(i, :), tmpl, tempo(i))/1000;
    end
    tW = reshape(tW, tSize);
end
