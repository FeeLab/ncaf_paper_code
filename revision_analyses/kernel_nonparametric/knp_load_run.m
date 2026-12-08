function R = knp_load_run(dataDir, runFile)
%KNP_LOAD_RUN Load the variables the non-parametric Fig 2 needs from one
%presorted *_aligned.mat file (the same files fig2.m loads).
%
%   R = knp_load_run(dataDir, runFile)
%
%   R.unitSigSparse  ndSparse spike indicator, nT x nTrials x nUnits
%   R.unitNum        unit IDs (one per 3rd-dimension slice)
%   R.np_fs, R.snipDelay, R.cW, R.isNoise, R.runFile
%
%   Use knp_get_unit(R, unitID) to extract one unit as a full matrix.

    S = load(fullfile(dataDir, runFile), 'unitSigSparse', 'unitNum', ...
        'np_fs', 'snipDelay', 'cW', 'isNoise');
    R = S;
    R.runFile = runFile;
end
