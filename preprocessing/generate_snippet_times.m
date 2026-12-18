file_path = fullfile('/mnt/feevault/sorting_outputs/', run_name);
catgt_path = fullfile(file_path, 'catgt_outputs');
raw_path = fullfile(file_path, 'catgt_outputs_raw');
snippet_path = fullfile('mnt/feevault/neuropixels/bonsai_outputs', run_name(1:10));

chanI = 39;
Nmax = 1000;

[audio, daq_sync, trigT, daq_fs, isCatch] = load_nidaq(catgt_path);
[np_sync, np_fs] = extract_np_sync_fast(catgt_path);
[snipT_aligned, distVals, snipT] = find_snippets_fast(raw_path, snippet_path, songTonset, daq_sync, np_sync, np_fs, songLength, chanI, Nmax);

snipDelay = median(snipT_aligned);

figure;
histogram(snipT_aligned*1000, 100);
xline(onsetDelay*1000, '--k');
xline(prctile(snipT_aligned*1000, [2.5, 97.5]), '--r');
xlabel('time in song (ms)');
