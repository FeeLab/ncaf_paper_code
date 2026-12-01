%% make_warped_presorted.m
% Builds time-warped copies (<run>_aligned_warped.mat) of the 12
% fig1.m LMAN runs with syllable ONSETS and OFFSETS as warp handles
% (find_edge_handles.m). Every motif is kept. All warping functions are in
% this folder (revision_analyses/warp/). See README_warping.md.
%
% Inputs:  ../../presorted_data/<run>_aligned.mat (the only source of motifs,
%          noise labels, trigger times and spikes) and the nidq audio in
%          <sorting root>/<run>/catgt_outputs.
% Outputs: ../../presorted_data/<run>_aligned_warped.mat, plus QC
%          figures, a log and a summary in ../outputs/warp/.
%
% Run from any folder:  run('<repo>/revision_analyses/warp/make_warped_presorted.m')

clear; close all;
here = fileparts(mfilename('fullpath'));
parent = fileparts(here);                       % revision_analyses (QC outputs go to its outputs/ folder)
repo = fileparts(parent);
addpath(here);                                  % all warping functions
addpath(fullfile(repo, 'preprocessing_utils'));
addpath(genpath(fullfile(repo, 'external')));   % SpikeGLX tools, ndSparse, colorcet

%% ---- settings ---------------------------------------------------------------
presortedDir = fullfile(repo, 'presorted_data');
outDir       = fullfile(parent, 'outputs', 'warp');
sortingRoots = {'/mnt/feevault/sorting_outputs', ...
                '/mnt/feevault-shared/jacobmw/sorting-results'};  % searched in order
runsToDo     = [];        % [] = all 12, or e.g. [6 11]
overwrite    = true;      % false = skip runs whose warped file already exists
opts.noiseW     = 0.05;
% syllable-edge settings (find_edge_handles)
opts.edges.gapDepth      = 0.6;    % a gap falls >= this fraction of the way from its neighbouring syllables to silence
opts.edges.gapEdgeFrac   = 0.5;    % gap edges: where loudness rises this fraction from the gap minimum to the nearest peak
opts.edges.minSylHeightFrac = 0.1; % syllable peaks must rise >= this fraction of the profile range above silence
opts.edges.minSylMs      = 8;      % shorter loud stretches between gaps are absorbed into the gap, ms
opts.edges.maxPreMs      = 60;     % edge search windows reach the adjacent gap minimum, at most this far outside the syllable, ms
opts.edges.minAboveMs    = 5;      % signal must stay above threshold this long after an onset / before an offset, ms
opts.edges.threshFracs   = 0.05:0.05:0.95;   % candidate onset thresholds (gap -> syllable level)
opts.edges.costFeature   = 'spectral';       % 'spectral' (band-averaged) or 'loudness'
opts.edges.costBands     = 32;     % frequency bands for the spectral cost
opts.edges.costPreMs     = 10;     % fixed cost window extends this far into the adjacent gap, ms
opts.edges.onsetLevelMs  = 20;     % edge span (first/last ms of the syllable) used to pick the narrowband signal and its level, ms
opts.edges.maxNoiseOverlapFrac = 0.05; % handles inside noise bursts (+/- guard) more often than this are not used, for any motif
opts.edges.maxEdgeInsideMs = 10;   % chosen edges may sit at most this far inside the syllable (after the onset / before the offset), ms
opts.edges.minDetectFrac = 0.9;    % thresholds must find the onset in this fraction of no-noise motifs
opts.edges.maxResidMs    = 10;     % onsets farther than this from the motif's linear fit are outliers, ms
opts.edges.modeGateK     = 4;      % onsets farther than max(maxResidMs, modeGateK*robust SD) from their run-wide median are removed
opts.edges.lockedSdMs    = 1.5;    % onsets with robust deviation SD <= this are already aligned: kept even with no alignment gain, ms
opts.edges.guardMs       = 10;     % onsets this close to a noise burst are not available, ms
opts.edges.noiseDurMs    = 50;     % minimum assumed burst length (noiseF is capped 50 ms after trigger)
opts.edges.tempoRange    = [0.8 1.25];       % plausible own-onset tempo (motif ms / template ms)

% {run, fig1 target unit, direction (1 up / 0 down)}
runList = {
    '2024-01-16_10687_nCAF_LMAN-X_1',               116, 1
    '2024-04-23_10847_LMAN_nCAF',                   148, 1
    '2024-04-27_10872_LMAN-X_nCAF_2',               187, 1
    '2024-07-24_10977_LMAN_nCAF',                    80, 1
    '2025-02-18_11208_Post-Advance_LMAN_BOTM_0',    868, 1
    '2025-02-21_11208_Post-Advance_LMAN_nCAF_0',    127, 1
    '2025-03-23_11238_LMAN_nCAF_0',                  62, 1
    '2025-11-12_Yellow33_Post-Advance_LMAN_BOTM_0',  73, 1
    '2024-02-28_10762_LMAN_nCAF_0',                 168, 0
    '2024-02-29_10762_LMAN_nCAF_1',                 161, 0
    '2025-06-11_11301_Post-Advance_LMAN_nCAF_0',    187, 0
    '2025-11-13_Yellow33_Post-Advance_LMAN_BOTM_0', 168, 0
    };
if isempty(runsToDo), runsToDo = 1:size(runList, 1); end

if ~exist(outDir, 'dir'), mkdir(outDir); end
diary(fullfile(outDir, 'make_warped_log.txt'));
fprintf('\n===== make_warped_presorted  %s =====\n', char(datetime('now')));
if isempty(gcp('nocreate')), parpool; end

%% ---- resolve source folders up front (fail fast) ------------------------------
catgtPaths = cell(size(runList, 1), 1);
for r = runsToDo
    run_name = runList{r, 1};
    assert(isfile(fullfile(presortedDir, [run_name '_aligned.mat'])), ...
        'missing presorted file for %s', run_name);
    for k = 1:numel(sortingRoots)
        p = fullfile(sortingRoots{k}, run_name, 'catgt_outputs');
        if ~isempty(dir(fullfile(p, [run_name '_g*_t0.nidq.bin'])))
            catgtPaths{r} = p;
            break
        end
    end
    assert(~isempty(catgtPaths{r}), 'no catgt nidq.bin found for %s', run_name);
    fprintf('%-48s <- %s\n', run_name, catgtPaths{r});
end

%% ---- process -----------------------------------------------------------------
fields = {'run_name', 'ok', 'nAligned', 'nKept', 'nKeptSilence', 'nKeptNoise', 'nSyl', ...
    'nHandles', 'nAnchorsUsed', 'handleLabels', 'handlesUsed', 'handlesUsedRigid', 'warpGainPct', 'nOrderRemoved', 'noiseOverlapPct', 'costGainPct', 'lockedOnsets', 'sylPresentPct', 'burstDurMs', 'nAllOnsetsSilence', 'nAllOnsetsNoise', 'nNoOnsets', 'meanOnsetsFound', 'nGatedOnsets', 'nOutlierOnsets', 'onsetSignals', ...
    'trigMode', 'nTempoOwn', 'nTempoDefault', 'tempoMedian', 'tempoIQR', ...
    'noiseWinStartMs', 'noiseWinEndMs', 'nUnits', 'nNoiseDetected', 'spikesRetained', ...
    'trigDelayUnwarped', 'trigDelayWarped', 'trigOffsetMs', 'trigShiftMedianMs', 'trigJitterUnwarpedMs', ...
    'trigJitterWarpedMs', 'loudSDUnwarped', 'loudSDWarped', 'minutes', 'error'};
rows = struct([]);

for r = runsToDo
    run_name = runList{r, 1};
    outFile  = fullfile(presortedDir, [run_name '_aligned_warped.mat']);
    if ~overwrite && isfile(outFile)
        fprintf('[%s] exists, skipping\n', run_name);
        continue
    end
    close all;
    row = cell2struct(repmat({NaN}, 1, numel(fields)), fields, 2);
    row.run_name = run_name; row.ok = false; row.error = ''; row.onsetSignals = ''; row.trigMode = ''; row.noiseOverlapPct = ''; row.costGainPct = ''; row.lockedOnsets = ''; row.handleLabels = ''; row.handlesUsed = ''; row.handlesUsedRigid = ''; row.warpGainPct = ''; row.sylPresentPct = '';
    try
        info = warp_presorted_run(run_name, fullfile(presortedDir, [run_name '_aligned.mat']), ...
            catgtPaths{r}, outFile, outDir, runList{r, 2}, opts);
        fn = fieldnames(info);
        for k = 1:numel(fn)
            if isfield(row, fn{k}), row.(fn{k}) = info.(fn{k}); end
        end
        % keep the helper-function diagnostic figures (cleanup / edge histograms)
        figs = findobj('Type', 'figure');
        for k = 1:numel(figs)
            exportgraphics(figs(k), fullfile(outDir, sprintf('%s_diag_%02d.png', run_name, figs(k).Number)));
        end
        fprintf(['[%s] done: all %d motifs warped; all used handles found in %d no-noise + %d noise motifs; ' ...
            'tempo 1 (no own estimate) in %d; trigger IQR %.1f -> %.1f ms; trigDelay %.4f -> %.4f s; %.1f min\n'], ...
            run_name, info.nKept, info.nAllOnsetsSilence, info.nAllOnsetsNoise, info.nTempoDefault, ...
            info.trigJitterUnwarpedMs, info.trigJitterWarpedMs, info.trigDelayUnwarped, ...
            info.trigDelayWarped, info.minutes);
    catch ME
        row.error = ME.message;
        fprintf(2, '[%s] FAILED: %s\n', run_name, getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
    if isempty(rows), rows = row; else, rows(end+1) = row; end %#ok<AGROW>
    summary = struct2table(rows, 'AsArray', true);
    writetable(summary, fullfile(outDir, 'warp_summary.csv'));
    close all;
end

if ~isempty(rows)
    disp(summary(:, {'run_name', 'ok', 'nKept', 'nSyl', 'nAllOnsetsSilence', 'nAllOnsetsNoise', ...
        'nTempoDefault', 'tempoMedian', 'trigJitterUnwarpedMs', 'trigJitterWarpedMs', ...
        'loudSDUnwarped', 'loudSDWarped', 'trigDelayUnwarped', 'trigDelayWarped'}));
end
diary off;
