# all_single_nCAF_birds

`all_single_nCAF_birds_figures.m` makes three figures of learning rate vs.
covariance with noise for the single-bird nCAF runs, from one per-unit pass
(fig4.m pipeline, baseline firing-rate correction on, flucFrac < 0.25):

1. `lman_cov_split_fits_fluc025.png`: LMAN units, separate straight-line fits
   for covariance > 0 and < 0.
2. `lman_cov_lme_fluc025.png`: LMAN units, mixed model
   `learnR ~ 1 + cov + (cov - 1 | run)` (shared offset, random slope per
   session), learning rate normalised by each session's slope.
3. `nido_cov_single_fit_fluc025.png`: non-LMAN units of every `*Nido*` run,
   single straight-line fit.

Run it from this folder. It reads **only** `../../presorted_data_new/<run>_aligned.mat`
and writes the figures, the per-unit tables (`lman_units.csv`,
`nido_nonlman_units.csv`) and the fit tables to `../outputs/all_single_nCAF_birds/`.
Set `recompute = false` to redraw from the saved per-unit tables.

Notes:

- Uses `learning_per_neuron`, `contingent_spikes`, `activity_noise_corr` and
  `fr_fluctuations` from `../../utils`. The covariance is a local copy of
  `activity_noise_corr` with `cov` in place of `corrcoef`.
- Units are kept if flucFrac < 0.25 and both learning rate and correlation are
  defined; fig4.m's refractory-period criterion is not used. presorted_data_new
  files have no single-unit flag for non-LMAN units.
- A unit whose out-of-window baseline is exactly 0 in some motif makes
  `learning_per_neuron` produce Inf; it is set to NaN (excluded) instead of
  stopping the run.
- Needs the Curve Fitting Toolbox and the Statistics and Machine Learning
  Toolbox, plus `../../external/ndSparse_G4_2021_03_16`.
- Not yet run in MATLAB. The Python port gave: LMAN covariance > 0 slope
  0.470 +/- 0.028 (n = 306), < 0 slope 0.296 +/- 0.076 (n = 214); LME beta
  0.429 [0.342, 0.515]; Nido single fit 0.013 [-0.006, 0.031] (614 units,
  8 sessions).
