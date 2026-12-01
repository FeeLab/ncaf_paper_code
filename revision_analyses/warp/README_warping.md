# Time-warped presorted files for the fig1 LMAN runs (`revision_analyses/warp/`)

`make_warped_presorted.m` writes `presorted_data/<run>_aligned_warped.mat` for the 12 LMAN targeted-unit runs in `figure_generation/fig1.m` (8 up-feedback, 4 down-feedback).

**Every motif in the aligned file is kept**, in the same order. Syllable **onsets and offsets** are the warp handles. Missing handles and the final segment of song are warped at the motif's own tempo.

## Run

```matlab
run('<repo>/revision_analyses/warp/make_warped_presorted.m')
```

- To process a subset, set `runsToDo` (indices into `runList`). `overwrite = false` skips runs that already have an output file.
- The script starts a parallel pool. It needs read access to `/mnt/feevault/sorting_outputs`. `2025-02-18_11208_Post-Advance_LMAN_BOTM_0` is read from `/mnt/feevault-shared/jacobmw/sorting-results`. Both roots are searched in order, and the first `catgt_outputs/<run>_g*_t0.nidq.bin` found is used.
- Memory: the spectrogram stack of the largest runs (11238, Yellow33 11-13) is about 11–13 GB in double precision, and the warped stack needs the same again. Spike warping is sparse.
- Settings are in `opts.edges` at the top of the batch script.
- QC figures, `make_warped_log.txt` and `warp_summary.csv` go to `revision_analyses/outputs/warp/`.

## Code

All warping functions are in this folder (`revision_analyses/warp/`); the batch script adds it to the path.

| file | role |
|---|---|
| `make_warped_presorted.m` | batch script (run list, settings, summary) |
| `warp_presorted_run.m` | one run: spectrograms, noise edges, handles, warp, QC, save |
| `find_edge_handles.m` | onset + offset handles: segmentation, per-edge tuning, selection, cleaning, tempo |
| `loo_handle_gain.m` | leave-one-out warp test of each candidate handle |
| `segment_mean_profile.m` | gap-first segmentation of the mean loudness profile |
| `clean_anchors.m` | outlier handles (run-level deviation gate, per-motif linear fit) |
| `estimate_tempo.m` | within-motif tempo |
| `anchor_map.m` | handle-based time map |
| `warp_anchor_spec.m`, `warp_anchor_spikes.m`, `warp_event_times.m` | apply the map to spectrograms, sparse spikes and event times |

`anchor_map.m` and `warp_anchor_spec.m` are also used by `revision_analyses/song_change_day/`, which must add this folder to its path.

From elsewhere in the repo: `preprocessing_utils/` (`load_nidaq`, `spectrogram_highres`, `find_noise_edges`, `name_from_path`) and `external/` (SpikeGLX tools, ndSparse).

## Inputs

- **`presorted_data/<run>_aligned.mat`** is the only source of motif onsets (`songTonset`), noise labels (`isNoise`), trigger times (`trigTcorr`, `trigDelay`) and spikes (`unitSigSparse`). Spikes are not re-extracted from phy.
- **`<root>/<run>/catgt_outputs/*.nidq.bin`** supplies the audio only, for the spectrograms and the noise-burst edges.

## Procedure

1. `spectrogram_highres` of **every** aligned motif at `songTonset`. No motif is dropped at any stage.
2. `find_noise_edges` gives per-trial noise-burst onsets and offsets.
3. **`find_edge_handles.m`** gives the handles and a tempo for each motif.
   - **Syllables are found from gaps first** (`segment_mean_profile.m`), on the loudness profile (summed log power) of the *mean no-noise spectrogram*:
     - The silence floor is the 2nd percentile of the profile. Every local minimum, and each quiet snippet end, is a gap candidate.
     - A minimum is a **gap** if loudness falls at least `gapDepth` (0.6) of the way from its neighbouring syllables down to the floor. The reference is the lower of the highest points on each side before loudness drops below the minimum; a side holding only silence is ignored. Dips within a syllable do not reach this depth.
     - Each gap extends to where loudness rises halfway (`gapEdgeFrac`) from the minimum toward its nearest significant peaks. A peak is significant if it stands at least `minSylHeightFrac` (10%) of the profile's range above the floor.
     - **Syllables** are the stretches between consecutive gaps. Loud stretches shorter than `minSylMs` (8) are absorbed into the gap. A stretch before the first gap (snippet starting mid-sound, as in 10872) has no observable onset and is not used.
   - **Handles**: every syllable's onset. Its offset too, if a gap follows it; a final syllable that runs to the snippet end has no observable offset. In template order: on1, off1, on2, off2, ...
   - **Detection** (offsets mirror onsets):

     | | onset | offset |
     |---|---|---|
     | search window | preceding gap minimum (at most `maxPreMs` = 60 ms before) to mid-syllable | mid-syllable to the following gap minimum (at most `maxPreMs` after) |
     | detection | first upward crossing; above threshold for `minAboveMs` (5) after it | last downward crossing; above threshold for `minAboveMs` before it. This is the onset detector on the time-reversed signal; the time is the last column above threshold |
     | threshold levels | preceding gap minimum → syllable level | following gap minimum → syllable level |
     | narrowband band | most contrast in the first `onsetLevelMs` (20) vs the preceding gap | most contrast in the last `onsetLevelMs` vs the following gap |
     | cost window (fixed) | [onset − `costPreMs` (10), offset] | [onset, offset + `costPreMs`] |
     | inside-syllable limit | median ≤ `maxEdgeInsideMs` (10) after the gap-defined onset | median ≤ `maxEdgeInsideMs` before the gap-defined offset |

     A crossing must start (onset) or end (offset) below threshold, so a gap that is closed in a given motif yields no edge.
   - **Per-edge signal and threshold**, tuned for alignment on no-noise motifs:
     - **Two signals are tried.** One is broadband loudness. The other is a *narrowband* signal: the mean log power of 3 adjacent bands (of 32, about 700 Hz together) centred on the band whose edge span stands most above its level at the adjacent gap minimum, relative to the motif-to-motif SD there. Narrowband elements barely register in broadband loudness. For example, the short whistle about 155 ms into 11238, just before the trigger, rises about 7× above the gap level on its own band but only about 1.8× in broadband.
     - **Threshold candidates**: `gapLevel + threshFracs*(sylLevel - gapLevel)`, fractions 0.05–0.95.
     - **Cost**: the motif-to-motif variance of the band-averaged spectrogram (32 bands) over the fixed window above, after shifting each motif by its edge deviation.
     - **Eligibility**: a candidate must find the edge in at least `minDetectFrac` (90%) of the no-noise motifs that contain the syllable, and must respect the inside-syllable limit. Edges in the gap are allowed. If nothing passes, the limit is relaxed (`tune.shiftRelaxed`). The minimum-cost (signal, threshold) pair is chosen.
   - **Syllable presence (truncated songs)**: some songs stop early; for example, 12–15% of 10847 motifs end after the trigger syllable. A syllable is *raw-absent* if the motif's mean loudness over its template span is below the midpoint between gap and syllable level. Spans more than half covered by the trial's own burst cannot be judged and count as present. A syllable is absent only if it and every later syllable are raw-absent (the song ended), so a quiet syllable inside a complete song is never dropped. Absent syllables get no edges (`warpSylPresent`).
   - **Edges of all motifs** are detected at the chosen thresholds. In noise trials, crossings inside that trial's burst ± `guardMs` (10 ms) are unavailable; if no burst was detected, the run-wide noise window is used.
   - **Noise bursts**: `find_noise_edges` only looks 50 ms past the trigger, so `noiseF` is capped. Burst length is therefore measured per run (`burstDurMs`), as the half-peak width of the median noise-minus-no-noise loudness aligned to each trial's noise onset. Each trial's burst runs from `noiseI` to `max(noiseF, noiseI + burstDurMs)`; `noiseDurMs` (50) is only a floor. Bursts last about 105 ms in 10687, 10847, 10872 and both 10762 runs, and about 50–60 ms in the other runs. The **noise window** (QC only) is the union of the per-trial burst range (1st–99th percentile) and the span where the noise-minus-silence mean loudness is above half its peak.
   - **Template handle**: the median over no-noise motifs. If an offset's template time is not before the next onset's, that offset is not used.
   - **Handle selection, the same for every motif**, so noise and no-noise trials are warped with the same handles:
     - *(i) Outside the noise bursts.* A handle's *noise overlap* is the probability that it falls inside a noise trial's burst ± `guardMs`. Every noise trial's burst interval (where a burst was detected) is paired with the handle times of all no-noise motifs, both measured relative to each motif's own trigger. This keeps the timing that handle and burst share through the song: the 11238 whistle, which always precedes its own trial's burst, scores 0.5%. Handles with overlap > `maxNoiseOverlapFrac` (5%) are not used.
     - *(ii) Leave-one-out warp test* (`loo_handle_gain.m`). The candidates are the handles that pass (i), cleaned as the final warp is. For each candidate, the no-noise motifs that contain it are warped twice with the real warp (`anchor_map` plus within-motif tempo): once with all candidates, and once with all candidates except this one. The cost is the across-motif variance of the band-averaged spectrogram over the template stretch between its neighbouring candidates; for the first candidate the stretch starts at song start, and for the last it runs to the snippet end. The handle passes if the variance is lower with it (`warpLooGain` > 0). The test is a single pass: each handle is judged with all other candidates present.
     - *Exception*: a handle already aligned in the unwarped time base passes (ii) without a gain. That means a robust SD of its no-noise deviation ≤ `lockedSdMs` (1.5 ms; `warpAnchorLocked`). The aligned files are locked to a syllable near the trigger. Its edge cannot be improved, but it is a precise handle; dropping it (Yellow33 on4, 8–11 ms before the trigger) made the warp interpolate the trigger over ~270 ms.
     - Dropped handles are still detected and saved (`warpAnchorsAll`).
     - *Why not a rigid shift*: an earlier rule shifted the whole syllable by the handle's deviation. That penalised accurate offsets of long syllables whose onset is already pinned, because the warp stretches between handles rather than shifting syllables. 11208 nCAF off3 scored −14.7% under that rule but +2.3% in the leave-one-out test (+40.5% near the edge). The rigid-shift result is still reported (`warpAnchorReliableRigid`, summary `costGainPct`, `handlesUsedRigid`).
   - **Outlier handles** (`clean_anchors.m`) are removed in two passes, followed by an ordering check:
     - *Run-level*: a handle is removed for a motif if its deviation from the template is more than max(`maxResidMs`, `modeGateK`·robust SD) (10 ms, 4) from that handle's median over no-noise motifs (`nGatedOnsets`). This catches detections on a different element of the syllable. For example, in 11208 nCAF about 7% of motifs had on2 and on4 both detected 20–30 ms late.
     - *Per motif*: with at least 3 handles, any handle more than `maxResidMs` from the motif's linear fit (handles vs template) is removed, worst first.
     - *Order*: each motif's found handles must be strictly increasing. Of a conflicting pair, the handle further from the motif's median deviation is removed (`nOrderRemoved`).
   - **Tempo** (motif ms per template ms) comes from the motif's own handles only (`estimate_tempo.m`): the least-squares slope of found handles against template handles. It needs at least 2 handles and a slope inside `tempoRange` ([0.8 1.25]); otherwise the motif gets tempo 1. `warpTempoSource` is 1 for own handles and 3 for the default.
4. **The warp** (`anchor_map.m`) uses only the handles each motif has:
   - between consecutive found handles: linear (a missing handle in between is spanned by that stretch of the same motif);
   - after the last found handle (the final segment of song, and any missing trailing handles): stretched at the motif's tempo;
   - before the first handle: shifted (pre-song silence). If the first handle is missing, the stretch before the first found handle is warped at the motif's tempo;
   - no handles found: stretched at the motif's tempo about song onset (t = 0).

   The same map is applied to spectrograms (`warp_anchor_spec.m`), to spikes (`warp_anchor_spikes.m`, which works on the sparse indices directly), and to `trigTcorr`, `noiseI` and `noiseF` (`warp_event_times.m`).

   Before warping, `trigTcorr` is shifted so that its median equals the aligned `trigDelay` (the value `fig1.m` uses). Each motif's jitter is kept, and `trigDelay` is then `median(warped trigTcorr)`. The shift is under 0.5 ms in every run except 10872. There the aligned `trigTcorr` sits a constant 83 ms before `trigDelay` (median 262.4 vs 345.5 ms), while the noise onsets begin 21 ms after `trigDelay` (14 ms in other runs), which confirms that `trigDelay` is correct. The shift is saved as `trigTcorrOffset`, and `trigTcorrUnwarped` keeps the original values.

## Output variables

Following the presorted convention, **`unitSigSparse` is the warped signal**. It has the same motifs, in the same order, as the aligned file.

| variable | meaning |
|---|---|
| `unitSigSparse` | ndSparse nT × nMotif × nUnits, warped |
| `songTonset` | all aligned motifs |
| `isNoise` | noise trials with a detected burst (`noiseI(k)` belongs to `find(isNoise)(k)`) |
| `isNoiseAligned` | the aligned noise labels |
| `trigTcorr`, `trigDelay` | warped time (s from song onset) |
| `noiseI`, `noiseF`, `noiseW` | burst onset/offset in warped time; `noiseW = 0.05` |
| `aTemplate`, `silenceTemplate`, `noiseTemplate` | mean warped spectrograms (all / no-noise / noise) |
| `songLength`, `cW`, `daq_fs`, `np_fs`, `unitNum`, `lman*`, `rp_violation`, `unitCOM`, `padIndices` | copied from the aligned file |
| `alignedIdx` | `1:nMotif` |
| `warpAnchors`, `warpTemplateAnchors` | times of the handles used, per motif (ms, NaN = not available), and their template times |
| `warpHandleUsedType` | 1 onset / 2 offset for each column of `warpAnchors` |
| `warpAnchorsAll`, `warpTemplateAnchorsAll` | all handles, including dropped ones (template NaN = not valid) |
| `warpHandleSyl`, `warpHandleType`, `warpHandleLabel` | syllable, type (1 onset, 2 offset) and label (`on1`, `off1`, ...) of each handle |
| `warpAnchorUsed`, `warpNoiseOverlap` | per handle: used, and its noise-overlap fraction |
| `warpAnchorReliable`, `warpLooGain`, `warpAnchorLocked` | per handle: passes the leave-one-out test or is already aligned; the leave-one-out gain (NaN = not a candidate); already aligned |
| `warpAnchorReliableRigid` | per handle: the earlier rigid-shift rule, for reference |
| `sylTemplateOnsetsAll`, `sylTemplateOffsetsAll` | template onset / offset of each syllable (offset NaN if not observable or not valid) |
| `warpSylPresent` | motif × syllable: syllable present (absent only when the song ended before it) |
| `warpTempo`, `warpTempoSource` | within-motif tempo per motif; source 1 = own handles, 3 = default 1 |
| `warpOnsetsFound` | handles found per motif |
| `noiseWindowMs` | estimated noise window (before the guard is applied) |
| `trigTcorrOffset` | s added to the aligned `trigTcorr` before warping |
| `trigTcorrUnwarped`, `trigDelayUnwarped`, `noiseIUnwarped`, `noiseFUnwarped`, `unwarpedTemplate` | unwarped counterparts |
| `warpInfo` | provenance, settings, tuning curves, counts |

## Outputs in `outputs/warp/`

- `<run>_warp_qc.png` has these panels:
  - unwarped mean spectrogram with template handles and the noise window, and the warped no-noise mean;
  - loudness across the day, before vs after warping (every motif, rows in time order). Noise trials are included, and their bursts show as bright patches near the trigger. Titles give the mean across-motif SD of loudness over no-noise trials;
  - the mean no-noise loudness profile in 5 equal-count blocks across the day, unwarped vs warped;
  - rasters and PSTHs of the fig1 target unit;
  - trigger jitter, and the distribution of handle deviations (no-noise vs noise);
  - motif tempo across the day, coloured by tempo source, and the number of handles found per motif.
- `<run>_diag_NN.png`: the handle figure from `find_edge_handles`. The top panel shows the mean no-noise and noise loudness, gaps (grey), search windows and thresholds (blue = onsets, green = offsets), the noise window, template handles and dropped handles (red dashed). The bottom panel shows each handle's tuning curve.
- `warp_summary.csv`, per run:
  - motif counts;
  - handle labels; used handles, and what the rigid rule would use;
  - per handle: noise overlap, leave-one-out gain (`warpGainPct`), rigid-shift gain, locked flags and signals;
  - syllable presence, burst length, outlier counts and tempo;
  - spikes retained;
  - trigger jitter and `trigDelay` (unwarped vs warped), and loudness SD (unwarped vs warped).
- `make_warped_log.txt` is the console log.

## Checks (Octave, on spectrograms rebuilt from the nidq audio)

- **Synthetic run** (4 syllables, tempo drift, noise hiding on4, a quiet intro note before syllable 2):
  - all offsets were detected exactly;
  - on4 was dropped (noise overlap 100%), and off4 was kept;
  - the spread of events at fixed template times after warping was 0.21–0.30 ms.
- **All 12 real runs**: handle selection under the leave-one-out test differed from the rigid-shift rule in 5 runs. Across-motif spectral variance over the whole song was equal or lower in every run (by up to 3.3%), and trigger IQR changed by ≤ 0.14 ms.

## Notes

- **Time axis in the QC figure.** Hours are `(songTonset − songTonset(first motif))/3600`, and `songTonset` is seconds from the start of the CatGT nidq file.
  - For song-triggered runs (`trigMode=TTL`, 9 of the 12 runs), CatGT concatenates the trigger files and removes the time between them. The axis is therefore *recorded* time, not clock time, and is labelled as such.
  - For `Timed` runs (11208 BOTM, Yellow33 11-12 and 11-13), the axis is time of day from the first motif.
  - Motif order is chronological in both cases. `warpInfo.trigMode` and `warpInfo.nFiles` record the acquisition mode.
- **Warped trigger IQR is expected to be slightly larger than unwarped.** Trigger jitter mostly reflects the trigger detector, not song tempo: a motif's trigger time correlates weakly with where its own song places the trigger point (r = −0.20 to 0.44). Estimates of song timing near the trigger also carry about 1 ms of their own uncertainty, which adds in quadrature. Judge the warp by song alignment (loudness SD, spectral variance), not by trigger IQR.
