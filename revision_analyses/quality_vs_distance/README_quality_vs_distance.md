# Sorting quality vs distance from the target (Fig 4d units)

`quality_vs_distance.py` tests whether the 89 Fig 4d single units sort worse when they are close to the targeted neuron.
For each unit it plots three spike-sorting quality metrics against the unit's distance from its run's target. Each
panel has a pooled ordinary-least-squares fit (metric ~ distance) and its 95% confidence band.

- **SNR**: template peak amplitude / noise level (SpikeInterface `snr`, peak sign negative, extremum).
- **d′ (LDA)**: separation of the unit from neighbouring units in PCA space after linear discriminant projection.
- **Sliding RP contamination**: the paper's `rpViolation`, i.e. the `fig4.m` filter `rp_violation < 0.3`.

## Inputs

- **Unit set and distances**: from `../unit_location_uncertainty`. Run that analysis first.
  - `outputs/unit_location_uncertainty/units_<run>.csv`: the `fig4.m` filter values. Column `fig4d` marks the
    89 units. `rpViol`, `learnR` and `phi` come from here.
  - `outputs/unit_location_uncertainty/unit_location_uncertainty.csv`: `dist_to_target`, the 3D distance between
    SpikeInterface unit locations, which equal the presorted `unitCOM` used in Fig 4d.
- **Quality metrics**: recomputed from each run's existing SortingAnalyzer (`/mnt/feevault/sorting_outputs/<run>/analyzer`,
  opened read-only and copied to memory). The analyzer's stored `quality_metrics` extension holds only
  `amplitude_median`, `sliding_rp_violation` and `amplitude_cutoff`. Principal components (5 per channel,
  `by_channel_local`, whitened) come from the analyzer's stored waveforms (≤ 500 per unit), so the raw recording is
  not needed.

**Sliding RP contamination uses the stored value, not a recomputation.** The paper's `rpViolation` equals the
`sliding_rp_violation` stored in each analyzer, which was computed with custom parameters: contamination steps of
0.0025 up to 0.4975, and ISIs below 0.5 ms excluded. `table` checks this equality in every run. Recomputing with
SpikeInterface defaults gives values up to about 0.1 different. That recomputed column is kept in `qm_<run>.csv`
but not used.

## Stages

| stage | does | needs |
|---|---|---|
| `metrics <run>` | quality metrics for one run → `qm_<run>.csv` | the SpikeInterface version that wrote the analyzer, plus scikit-learn |
| `table` | joins the Fig 4d units, distances and metrics → `quality_vs_distance_units.csv` | numpy, pandas |
| `plot` | the figure and fit table | numpy, scipy, pandas, matplotlib |
| `all` | `metrics` for every run (reuses existing `qm_<run>.csv` unless `--force`) → `table` → `plot` | all of the above |

## Use the matching SpikeInterface version

`metrics` stops if the installed SpikeInterface differs from the version recorded in the analyzer's
`extensions/quality_metrics/info.json`. `all` launches each run under the interpreter registered for its version.

| run | SpikeInterface |
|---|---|
| 2024-04-27_10872_LMAN-X_nCAF_2 | 0.101.1 |
| 2025-02-21_11208_Post-Advance_LMAN_nCAF_0 | 0.101.1 |
| 2025-02-18_11208_Post-Advance_LMAN_BOTM_0 | 0.102.1 |
| 2025-11-12_Yellow33_Post-Advance_LMAN_BOTM_0 | 0.102.1 |

## Environments

- **Main environment** (`table`, `plot`, `all`): numpy, scipy, pandas, matplotlib.
- **One environment per SpikeInterface version** (`metrics`):
  `pip install "spikeinterface==0.101.1" "numcodecs<0.16" "numpy<2" pandas "scikit-learn<1.7"`, and the same with
  `0.102.1`. `numcodecs >= 0.16` breaks zarr's import in these releases, and the PCA step needs scikit-learn.
  `rp_violation` is not computed, because it needs numba.

## Run

**Figure only (seconds; main environment).** This reads the precomputed table shipped in this folder,
`quality_vs_distance_units.csv`:

```bash
python quality_vs_distance.py plot
```

Pass `--units <csv>` to plot a different table, for example one rebuilt by `table`.

**Full recompute from the analyzers (about 1.5 h).** This is optional and needed only to rebuild the table:

```bash
python quality_vs_distance.py all \
    --si-python 0.101.1=/path/to/si0101/bin/python \
    --si-python 0.102.1=/path/to/si0102/bin/python \
    --parallel
```

`all` writes its own table to `outputs/quality_vs_distance/` and plots from that table, not the shipped one.

`metrics` is the slow stage. Measured per run with `--n-jobs 8`:

| step | time per run |
|---|---|
| analyzer load and in-memory copy | 2–6 min |
| principal components | 2.5–7 min |
| PCA-based metrics (mostly nearest-neighbour, then isolation distance and L-ratio) | 25–90 min |

The total is about 35 min for most runs and about 100 min for 11208 BOTM, which has 1,039 sorted units. These
metrics are computed over all sorted units, not just the Fig 4d units, because they compare each unit with its
neighbours.

## Shipped table

`quality_vs_distance_units.csv` is the 89-unit table from the development run of this same computation: the same
`metrics` settings and version-matched SpikeInterface, with distances from the location table. It has the same
columns that `table` writes. The `plot` stage on this table reproduces the development figure byte for byte. Its
distances match the current `unit_location_uncertainty.csv` to within 0.005 µm (CSV rounding).

## Outputs (`revision_analyses/outputs/quality_vs_distance/`)

- `qm_<run>.csv`: every sorted unit of the run (index = phy cluster id = analyzer unit id).
- `quality_vs_distance_units.csv`: one row per Fig 4d unit, with distance, `learnR`, `phi`, the paper's `rpViol`
  and `flucFrac`, and the recomputed metrics. Besides the plotted ones these are isolation distance, L-ratio,
  nearest-neighbour hit/miss rate, ISI violation ratio, amplitude cutoff, presence ratio, amplitude median, firing
  rate and spike count.
- `quality_vs_distance_regressions.png` / `.pdf`: the figure.
- `quality_vs_distance_regressions_fits.csv`: per panel, the slope (per µm) with its 95% CI, intercept, R², p and n.

## Caveats

- **Pooled fit.** One OLS line through all 89 units ignores differences between runs. 61 of the 89 units come from
  11208 BOTM. A within-run test (n-weighted mean within-run Spearman ρ, with distances permuted within run) gave the
  same answer during development (p ≥ 0.06 for all three metrics), but that test is not part of this script.
- **Subsampled waveforms.** The PCA metrics use the analyzer's ≤ 500 stored waveforms per unit, not every spike.
- **Uninformative metrics.** Amplitude cutoff is 0 and presence ratio is 1 for all 89 units.
- **L-ratio.** SpikeInterface's L-ratio values are unusually large here (median about 8.6), so treat them with caution.
