%% run_select_units_zscore.m
% Unit selection for the Fig 2 precise-timing analysis by z-score cutoffs.
% Runs select_units_zscore on each presorted dataset, saves per-run cutoff
% scatters, curves of passing units and score tables, and writes one combined
% table of every candidate unit.
%
% Place this folder at ncaf_paper_code/revision_analyses/precise_timing_quality_metrics/
% and run it from there.

addpath('../../utils');
addpath('../../external/ndSparse_G4_2021_03_16');

dataNew = '../../presorted_data_new';   % datasets to score
dataOld = '../../presorted_data';       % old copies that carry snipDelay
outDir  = '../outputs/precise_timing_quality_metrics';
zThresh = 1.5;

% Each row: run name, Fig 2 units in that run (highlighted in the scatter),
% and the delay to use if the old file has no snipDelay ([] = use old file).
runs = {
    '2024-11-18_11085_LMAN_nCAF',                                          [58 59 61],          []
    '2024-11-21_11085_LMAN_nCAF',                                          [62 65],             []
    '2024-11-24_11085_LMAN_nCAF',                                          [63 64 68 71 75],    []
    '2025-11-18_Yellow33_Post-Advance_LMAN_Precise-Alignment_BOTM_1',      [148 153],           []
    '2025-11-19_Yellow33_Post-Advance_LMAN_Precise-Alignment_BOTM_0',      [36 38],             []
    '2025-12-05_11384_Post-Advance_LMAN_Precise-Timing_BOTM_1',            214,                 []
    % 11110 has no snipDelay anywhere; 0.294 s = trigDelay in presorted_data_new
    % (0.299 s) minus 5.0 ms, the lag that aligns its mean noise-correlation
    % curve with the Fig 2 units'. Replace with the real snipDelay if found.
    '2024-12-11_11110_LMAN_nCAF',                                          [],                  0.294
    };

allT = table();
for r = 1:size(runs, 1)
    name = runs{r, 1};
    f    = fullfile(dataNew, [name '_aligned.mat']);
    args = {'ZThresh', zThresh, 'Highlight', runs{r, 2}, 'OutDir', outDir};
    if ~isempty(runs{r, 3})
        args = [args, {'Delay', runs{r, 3}}];
    else
        fOld = fullfile(dataOld, [name '_aligned.mat']);
        if exist(fOld, 'file'), args = [args, {'DelayFrom', fOld}]; end
    end
    [T, info] = select_units_zscore(f, args{:});
    T.run   = repmat(string(name), height(T), 1);
    T.delay = repmat(info.delay, height(T), 1);
    T = movevars(T, {'run', 'delay'}, 'Before', 1);
    allT = [allT; T]; %#ok<AGROW>
    close all;
end

writetable(allT, fullfile(outDir, 'unit_zscores_all_runs.csv'));
passing = allT(allT.pass, {'run', 'unit', 'single', 'corrZ', 'learnZ', 'learnPeakMs', 'highlighted'});
writetable(passing, fullfile(outDir, 'passing_units.csv'));
fprintf('\n%d units pass z >= %.2f on both (%d were Fig 2 units):\n', ...
    height(passing), zThresh, nnz(passing.highlighted));
disp(passing);
