



%run to align snip values for
run_name = "2024-12-11_11110_LMAN_nCAF";
load(fullfile('presorted_data_new', strcat(run_name, "_aligned.mat")));

%folder containing catgt raw outputs
raw_path = fullfile('/home/jodie/data/analysis/', run_name, 'catgt_outputs_raw');
catgt_path = fullfile('/mnt/feevault/sorting_outputs/', run_name, 'catgt_outputs');

%folder containing .wav snippet files for this run
snippet_path = fullfile('/mnt/feevault/neuropixels/bonsai_outputs', run_name(1:10));

%channel saved in snippet files
%saved channel is smallest index of set of pads used for targeting
chanI = 39;

%number of snippets used for alignment
Nmax = 100;

[audio, daq_sync, trigT, daq_fs, isCatch] = load_nidaq(raw_path);
[np_sync, np_fs] = extract_np_sync_fast(raw_path);
[snipT_aligned, distVals, snipT] = find_snippets_fast(raw_path, snippet_path, songTonset, daq_sync, np_sync, np_fs, songLength, chanI, Nmax);

snipDelay = median(snipT_aligned);

figure;
histogram(snipT_aligned*1000, 100);
xline(onsetDelay*1000, '--k');
xline(prctile(snipT_aligned*1000, [2.5, 97.5]), '--r');
xlabel('time in song (ms)');


save(fullfile('presorted_data_new', strcat(run_name, "_aligned.mat")), 'snipDelay', '-append');