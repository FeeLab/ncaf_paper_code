%% import_align_detect_LMAN_new.m
% this script imports data from a spike sorting pipeline, aligns spiking 
% to song, and detects the boundaries of LMAN based on that song-aligned
% activity. Results are saved to a .mat output file. It has been updated
% to improve localization and eliminate bugs.

%% Initial parameters
close all;
clear; 
addpath('../utils');
addpath('../preprocessing_utils');
addpath('../external/SpikeGLX_Datafile_Tools/MATLAB');
addpath('../external/npy-matlab/npy-matlab');
addpath('../external/ndSparse_G4_2021_03_16');
addpath('../external/colorcet');

% THINGS TO SET
% Name of the experiment
run_name = '2025-06-16_11301_Post-Advance_LMAN_nCAF-Eligibility_0';
% Path to sorting outputs
file_path = fullfile('/media/feevault-data0-shared/joebob/sorting_outputs/', run_name);
% Place to save output
out_path = "../presorted_data_new";
% Flag on whether to base motif ends, etc. on previous output
reuse_old_values = false;
% Flag on whether to save audio
save_audio = true;

% Define sub-directory paths
catgt_path = fullfile(file_path, 'catgt_outputs');
ks_path = fullfile(file_path, 'phy_outputs');
analyzer_path = fullfile(file_path, 'analyzer');

% If we want to reuse old values and they exist,
if (reuse_old_values && ...
        exist("../presorted_data/"+run_name+"_aligned.mat", 'file'))
    
    % Load the old file
    load("../presorted_data/"+run_name+"_aligned.mat");

    % Save the old unit numbers
    oldUnitNum = double(unitNum(:));
    
    % Note that old values are in the workspace
    old_values_loaded = true;

% Otherwise, 
else

    % Indicate there are no old units
    oldUnitNum = [];

    % note that old values are not in the workspace
    old_values_loaded = false;

    cW = 0.12; % Default contingent window
    warning("Contingent window is assumed to be %d ms long.\n"+...
        "Change cW if this is not the case\n", cW*1e3);

end

%% Import and process audio data
%load ADC inputs and sync signals from both streams
[audio, daq_sync, trigT, daq_fs, ~] = load_nidaq(catgt_path);
[np_sync, np_fs] = extract_np_sync_fast(catgt_path);

if ~old_values_loaded
    %define start and end of song based on initial motifs
    [~, songLength, trigDelay] = define_song_edges(audio, trigT, daq_fs);

    %times of song onset
    songT = trigT-trigDelay;
    
    %align to onset of target syllable
    [onsets, trigT, songT] = align_to_onset(audio, trigT, songT, daq_fs);
    songTonset = onsets - median(onsets-songT);
    trigTcorr = trigT-songTonset;
    trigDelay = median(trigTcorr); 
end

%% Additional audio processing
%compute spectrograms with 1 ms resolution
[upStack, tspec] = spectrogram_highres(audio, songTonset, ...
    daq_fs, songLength);
aTemplate = mean(upStack, 3);

%find noise bursts
if ~old_values_loaded
    isNoise = find_noise_motifs(upStack);
end
isNoise = logical(isNoise);
[noiseI, noiseF, ~] = find_noise_edges(audio, songTonset, ...
    trigDelay, daq_fs, isNoise);
noiseW = median(noiseF - noiseI);

%average song without noise burst
silenceTemplate = mean(upStack(:, :, ~isNoise), 3);

%% Get pad-wise learning
if ~exist('padSignal', 'var')
    if exist('padSigSparse', 'var')
        padSignal = full(padSigSparse);
    else
        % Calculate threshold crossing signal from pads
        [padSignal, padIndices] = align_pads_to_song_spikes(catgt_path, ...
            songTonset, daq_sync, np_sync, daq_fs, np_fs, songLength, 4);
    end
end

%% Load spiking data
includeUnsorted = false; % Include unsorted units
includeNoise = false;    % Include noise units
includeMUA =   true;     % Include MUA units

% Load all spike times
[spikeCl, spikeT, spikeTemps, clGroup, cID] = load_spike_times_new(ks_path, np_fs);

% --- Make cID the single reference ordering for all per-unit arrays ---
cID = double(cID(:));
[cID, ord] = sort(cID);          % tsv row order is not guaranteed
clGroup = clGroup(ord);

% Drop spikes from clusters not listed in cluster_group.tsv
inTsv = ismember(spikeCl, cID);
if ~all(inTsv)
    warning('Dropping %d spikes from %d clusters missing from cluster_group.tsv', ...
        nnz(~inTsv), numel(unique(spikeCl(~inTsv))));
    spikeCl = spikeCl(inTsv); spikeT = spikeT(inTsv); spikeTemps = spikeTemps(inTsv);
end

% Drop tsv rows that have no spikes (would give NaN templates/locations)
hasSpk = ismember(cID, spikeCl);
if ~all(hasSpk)
    warning('Dropping %d clusters with no spikes', nnz(~hasSpk));
    cID = cID(hasSpk); clGroup = clGroup(hasSpk);
end

% Find which templates correspond to which spikes
clTmps = cell(1, numel(clGroup));
for i = 1:numel(clTmps)
    clTmps{i} = unique(spikeTemps(spikeCl == cID(i)));
end

% Load unit locations
unitLocs = readNPY(analyzer_path + "/extensions/unit_locations/" + ...
    "unit_locations.npy");
unitLocsCl = zeros(numel(clTmps), size(unitLocs,2));

for i = 1:size(unitLocsCl, 1)
    unitLocsCl(i,:) = mean(unitLocs(clTmps{i}+1,:), 1);
end

unitLocs = unitLocsCl;
clear unitLocsCl;

% Remove unsorted units if indicated
if ~includeUnsorted
    isUnsortedUnit = strcmp(clGroup, 'unsorted');
    unsortedCl = cID(strcmp(clGroup, 'unsorted'));
    isUnsortedSpike = ismember(spikeCl, unsortedCl);
    spikeT(isUnsortedSpike) = [];
    spikeCl(isUnsortedSpike) = [];
    cID = cID(~isUnsortedUnit);
    unitLocs = unitLocs(~isUnsortedUnit, :);
    clGroup = clGroup(~isUnsortedUnit);
    spikeTemps(isUnsortedSpike) = [];
    
end

% Remove noise units if indicated
if ~includeNoise
    isNoiseUnit = strcmp(clGroup, 'noise');
    noiseCl = cID(strcmp(clGroup, 'noise'));
    isNoiseSpike = ismember(spikeCl, noiseCl);
    spikeT(isNoiseSpike) = [];
    spikeCl(isNoiseSpike) = [];
    cID = cID(~isNoiseUnit);
    unitLocs = unitLocs(~isNoiseUnit, :);
    clGroup = clGroup(~isNoiseUnit);
    spikeTemps(isNoiseSpike) = [];
    
end

% Remove MUA units if indicated
if ~includeMUA
    isMUA = strcmp(clGroup, 'mua');
    muaCl = cID(isMUA);
    isMUASpike = ismember(spikeCl, muaCl);
    spikeT(isMUASpike) = [];
    spikeCl(isMUASpike) = [];
    cID = cID(~isMUA);
    unitLocs = unitLocs(~isMUA, :);
    clGroup = clGroup(~isMUA);
    spikeTemps(isMUASpike) = [];
end

% Count up the number of remaining clusters
numCl = numel(cID);
unitNum = cID;

% Flag which units are single units
isSingleUnit = strcmp(clGroup, 'good');

%% Get unit-wise signal
if exist("unitSigSparse", 'var') && isequal(oldUnitNum, cID)
    unitSignal = full(unitSigSparse);          % saved signal matches current units
else
    [unitSignal, unitNum] = align_spikes_to_song(spikeCl, songTonset, ...
        spikeT, daq_sync, np_sync, daq_fs, np_fs, songLength);
end

unitNum = double(unitNum(:));                  % int32 from unique(); keep a consistent type

if ~isequal(unitNum, cID)
    error('unitNum (%d) does not match cID (%d): per-unit arrays are misaligned', ...
        numel(unitNum), numel(cID));
end

%% find LMAN bounds
unitCOM = unitLocs;

%define LMAN boundaries on each shank independently
shankID = assign_shanks_to_units(catgt_path, unitCOM);
shankInd = unique(shankID);
lmanBounds = zeros(numel(shankInd), 2);
lmanUnits = zeros(size(unitNum), 'logical');
figure;
for i = 1:numel(shankInd)
    plotAx = subplot(1, numel(shankInd), i);
    hold on;
    shankUnits = shankID==shankInd(i);
    %initial bounds from burst index
    lmanBounds(i,:) = lman_bounds_from_pads_new(padSignal, trigDelay, catgt_path, np_fs, shankInd(i), plotAx);

    b = lmanBounds(i,:); if any(isfinite(b)), yline(plotAx, b(isfinite(b)), '-r'); end
    lmanUnits(unitCOM(:, 2)>lmanBounds(i, 1) & unitCOM(:, 2)<lmanBounds(i, 2) & shankUnits) = 1;
    scatter3(plotAx, unitCOM(lmanUnits&shankUnits&isSingleUnit, 1), unitCOM(lmanUnits&shankUnits&isSingleUnit, 2), unitNum(lmanUnits&shankUnits&isSingleUnit), [], 'r', 'filled');
    scatter3(plotAx, unitCOM(lmanUnits&shankUnits&~isSingleUnit, 1), unitCOM(lmanUnits&shankUnits&~isSingleUnit, 2), unitNum(lmanUnits&shankUnits&~isSingleUnit), [], 'r');
    scatter3(plotAx, unitCOM(~lmanUnits&shankUnits&isSingleUnit, 1), unitCOM(~lmanUnits&shankUnits&isSingleUnit, 2), unitNum(~lmanUnits&shankUnits&isSingleUnit), [], 'g', 'filled');
    scatter3(plotAx, unitCOM(~lmanUnits&shankUnits&~isSingleUnit, 1), unitCOM(~lmanUnits&shankUnits&~isSingleUnit, 2), unitNum(~lmanUnits&shankUnits&~isSingleUnit), [], 'g');

end

fprintf("Shanks:\n");
disp(shankInd);
fprintf("Sizes:\n");
disp(diff(lmanBounds,1,2));

lmanNum = unitNum(lmanUnits); %unit indices of LMAN units
lmanSingleUnit = isSingleUnit(lmanUnits); %boolean of LMAN unit quality

%% save alignment output
padSigSparse = ndSparse(padSignal);
unitSigSparse = ndSparse(unitSignal);

save(fullfile(out_path, strcat(run_name, '_aligned.mat')), "run_name",...
    "trigTcorr", "songTonset", "songLength", "aTemplate",...
    "daq_fs", "np_fs", "unitNum", "unitSigSparse",...
    "padSigSparse", "trigDelay", "lmanNum","lmanSingleUnit", ...
    "lmanUnits", "isNoise", "unitCOM", ...
    "noiseI", "noiseF", "noiseW", "cW", "lmanBounds", 'shankInd', ...
    "silenceTemplate");

% If indicated, save the audio file
if save_audio
    audio = single(audio);
    save(fullfile(out_path, "audio_files", ...
        strcat(run_name, '_audio.mat')), 'audio', '-v7.3');
end
