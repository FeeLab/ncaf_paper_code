function U = knp_get_unit(R, unitID)
%KNP_GET_UNIT Extract one unit from a run loaded by knp_load_run.
%
%   U = knp_get_unit(R, unitID)
%
%   U.unitSignal  full nT x nTrials spike indicator of unit unitID. This is
%                 the same array fig2.m passes to the repo curve functions
%                 as unitSignal(:,:,unitNum==unitI), but only one unit is
%                 expanded (fig2.m expands the whole run with full()).
%   U.np_fs, U.snipDelay, U.cW, U.isNoise (logical row), U.unit, U.runFile

    j = find(R.unitNum(:) == unitID);
    if numel(j) ~= 1
        error('knp_get_unit:unit', 'Unit %d found %d times in %s', ...
            unitID, numel(j), R.runFile);
    end
    sig = full(R.unitSigSparse(:, :, j));
    U.unitSignal = reshape(sig, size(sig, 1), size(sig, 2));
    U.np_fs = double(R.np_fs);
    U.snipDelay = double(R.snipDelay);
    U.cW = double(R.cW);
    U.isNoise = logical(R.isNoise(:))';
    U.unit = unitID;
    U.runFile = R.runFile;
end
