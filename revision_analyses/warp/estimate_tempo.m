function TP = estimate_tempo(A, T, opts)
%ESTIMATE_TEMPO Within-motif tempo (motif ms per template ms) for each motif.
%   Only the motif's own onsets are used; neighbouring motifs are not.
%   Tempo is the least-squares slope of the motif's found onsets against the
%   template onsets. It needs at least 2 found onsets and a slope inside
%   opts.tempoRange. Otherwise the motif gets tempo 1, i.e. no stretch: the
%   stretches beyond its found onsets are shifted, not scaled.
%
%   A     nM x nA onsets per motif (ms, NaN = not available)
%   T     1 x nA template onsets (ms)
%   opts  tempoRange ([0.8 1.25])
%
%   TP.tempo   1 x nM tempo used for warping
%   TP.own     1 x nM least-squares slope (NaN if < 2 onsets)
%   TP.source  1 x nM: 1 = own onsets, 3 = default 1 (no usable own estimate)

    if nargin < 3, opts = struct(); end
    if ~isfield(opts, 'tempoRange'), opts.tempoRange = [0.8 1.25]; end
    nM = size(A, 1);
    own = nan(1, nM);
    for i = 1:nM
        f = ~isnan(A(i, :));
        if sum(f) >= 2
            p = polyfit(T(f), A(i, f), 1);
            own(i) = p(1);
        end
    end
    use = own >= opts.tempoRange(1) & own <= opts.tempoRange(2);
    tempo = ones(1, nM);
    tempo(use) = own(use);
    source = 3*ones(1, nM);
    source(use) = 1;
    TP = struct('tempo', tempo, 'own', own, 'source', source);
end
