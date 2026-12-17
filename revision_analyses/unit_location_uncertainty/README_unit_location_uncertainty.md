# Unit location uncertainty (Fig 4d units)

`unit_location_uncertainty.py` estimates how uncertain SpikeInterface's unit locations are for the 89 single
units in Fig 4d. These locations are the `unitCOM` values used for distance from the target neuron.

## What it does

1. **Selects the units (`select`).** Python port of `fig4.m`'s population filter on the four `fig4.m` runs:
   `flucFrac < 0.25`, `rp_violation < 0.3`, defined `learnR` and `phi`, with `correctBaseline = true`.
   It keeps units that also have `lmanSingleUnit`. The stage checks the totals against the preprint legend:
   89 single units (Fig 4d) and 52 multi-units (Fig 4e).
2. **Bootstraps the template (`bootstrap`, one run at a time).** For each unit it does the following:
   - resamples the analyzer's stored waveforms with replacement (the `random_spikes` subset, 500 per unit),
     2,000 times by default;
   - averages each resample into a template;
   - re-runs SpikeInterface's own `compute_monopolar_triangulation` with its stored default parameters.

   Before bootstrapping it runs two checks:
   - the stored locations must equal the presorted `unitCOM`, which confirms the unit-ID mapping;
   - re-localizing each full-subset template must reproduce the stored location.
3. **Summarises (`summarize`).** Writes one row per unit with:
   - the bootstrap SD along x, y and z, and in 3D (√ of the summed variances);
   - the fraction of resamples whose z sits on the 1 µm lower bound;
   - the 95% ellipsoid semi-axes;
   - the distance to the run's target with a bootstrap 95% CI.

   It also plots the four histograms (x, y, z, 3D combined).

## Use the matching SpikeInterface version

Monopolar triangulation changed between SpikeInterface releases, and the change moves locations by up to about 5 µm.
In 0.101.1 it always recomputes a 75 µm radius set of channels. In 0.102.x it uses the analyzer's own sparsity.
Each run must therefore be bootstrapped with the version that wrote its analyzer, recorded in
`analyzer/extensions/unit_locations/info.json`:

| run | SpikeInterface |
|---|---|
| 2024-04-27_10872_LMAN-X_nCAF_2 | 0.101.1 |
| 2025-02-21_11208_Post-Advance_LMAN_nCAF_0 | 0.101.1 |
| 2025-02-18_11208_Post-Advance_LMAN_BOTM_0 | 0.102.1 |
| 2025-11-12_Yellow33_Post-Advance_LMAN_BOTM_0 | 0.102.1 |

`bootstrap` stops if the installed version does not match the analyzer's. `all` launches each run's bootstrap
with the interpreter you register for that version.

## Environments

- **Main environment** (runs `select` and `summarize`): numpy, scipy, pandas, matplotlib, and `mat-io`
  (`pip install mat-io`, imported as `matio`; it reads the ndSparse objects in the presorted `.mat` files).
- **One environment per SpikeInterface version** (runs `bootstrap`):
  `pip install "spikeinterface==0.101.1" "numcodecs<0.16" "numpy<2" pandas`, and the same with `0.102.1`.
  `numcodecs >= 0.16` breaks zarr's import in these releases.

## Run

```bash
python unit_location_uncertainty.py all \
    --si-python 0.101.1=/path/to/si0101/bin/python \
    --si-python 0.102.1=/path/to/si0102/bin/python \
    --parallel
```

Stages can also be run separately: `select`, `bootstrap <run>` (under the matching interpreter), then `summarize`.
`select` uses the cached `units_<run>.csv` unless you pass `--force`. With `--parallel` the full pipeline takes
about 10 min for `select` and about 10 min for `bootstrap`, which is set by the 61-unit 11208 BOTM run.

## Outputs (`revision_analyses/outputs/unit_location_uncertainty/`)

- `units_<run>.csv`: every LMAN unit with its filter metrics. Column `fig4d` marks the analysed set.
- `boot_<run>.npz`: per-unit bootstrap locations (B × 3, µm), the stored locations, the re-localization check,
  and the SpikeInterface versions used.
- `unit_location_uncertainty.csv`: the per-unit summary.
- `unit_location_uncertainty_hist.png` / `.pdf`: the four histograms.

## Caveats

- **The z lower bound.** SpikeInterface's fit cannot place the source closer than 1 µm to the probe plane
  (`make_initial_guess_and_bounds`). Most units sit on that bound in nearly every resample, so their near-zero
  z SD comes from the bound, not real precision. The z histogram shows these "pinned" units separately.
- **What the bootstrap measures.** Only sampling error from averaging the stored 500-waveform subset. It does not
  include differences between location methods (spike-cloud mean, density peak, template fit). For the 11208 nCAF
  units those differences are 6–28 µm, much larger than the sampling error.
