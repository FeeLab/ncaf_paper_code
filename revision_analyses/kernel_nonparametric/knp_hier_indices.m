function idx = knp_hier_indices(birdID, expID)
%KNP_HIER_INDICES One draw of a hierarchical bootstrap over birds,
%experiments and units.
%
%   idx = knp_hier_indices(birdID, expID)
%
%   birdID : nUnits x 1 numeric bird label of each unit
%   expID  : nUnits x 1 numeric experiment (recording run) label of each unit
%
%   Level 1: draw as many birds as there are birds, with replacement.
%   Level 2: for each drawn bird, draw as many of ITS experiments as it has,
%            with replacement.
%   Level 3: for each drawn experiment, draw as many of ITS units as it has,
%            with replacement.
%   idx (column vector) lists the drawn unit indices, with repeats. Its
%   length varies from draw to draw.
%
%   Experiments are nested in birds: the same expID under two birds is
%   treated as two different experiments.

    birdID = birdID(:);
    expID = expID(:);
    [~, ~, b] = unique(birdID);
    [~, ~, e] = unique([b expID], 'rows');   % nested experiment labels

    nB = max(b);
    idx = zeros(0, 1);
    for bi = randi(nB, nB, 1)'
        exps = unique(e(b == bi));
        nE = numel(exps);
        for ei = exps(randi(nE, nE, 1))'
            units = find(e == ei);
            nUe = numel(units);
            idx = [idx; units(randi(nUe, nUe, 1))]; %#ok<AGROW>
        end
    end
end
