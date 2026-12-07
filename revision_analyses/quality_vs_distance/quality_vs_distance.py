#!/usr/bin/env python
"""Spike-sorting quality vs distance from the target neuron, for the Fig 4d single units.

Question: are units close to the targeted neuron sorted worse (lower SNR, poorer cluster separation, more
refractory-period contamination) than distant ones? Each Fig 4d unit's quality metrics are plotted against
its distance from the run's target, with a pooled ordinary-least-squares fit (metric ~ distance) and its
95% confidence band.

Unit set and distances come from ../unit_location_uncertainty (run that analysis first):
    outputs/unit_location_uncertainty/units_<run>.csv          fig4.m filter values; column fig4d marks the 89 units
    outputs/unit_location_uncertainty/unit_location_uncertainty.csv
                                                               dist_to_target = 3D distance between SpikeInterface
                                                               unit locations (= presorted unitCOM), in um
Sliding RP contamination is the paper's rpViolation (the fig4.m rp_violation < 0.3 filter). It equals the
sliding_rp_violation stored in each analyzer's quality_metrics extension, which used custom parameters; the
`table` stage checks this. SpikeInterface's default parameters give values up to ~0.1 different, so the
recomputed sliding_rp_violation column is NOT used for the figure.

The other metrics are recomputed from each run's existing SortingAnalyzer (read-only), because the stored
quality_metrics extension holds only amplitude_median, sliding_rp_violation and amplitude_cutoff. Principal
components (5 per channel, by_channel_local, whitened) are computed from the analyzer's stored waveforms
(random_spikes subset, <= 500 per unit), so the raw recording is not needed.

Version matching: each run's metrics are computed with the SpikeInterface version that wrote its analyzer
(read from analyzer/extensions/quality_metrics/info.json). `metrics` refuses to run on a mismatch; `all`
launches each run under the interpreter registered for that version (--si-python).

Precomputed table: quality_vs_distance_units.csv in this folder holds the 89-unit table already computed this way,
so the figure can be regenerated in seconds without recomputing any metrics:
    python quality_vs_distance.py plot
The metrics stage is slow (load + PCA 2-13 min per run, then the PCA-based metrics 25-90 min per run, mostly the
nearest-neighbour metric); run it only to rebuild the table from the analyzers.

Stages (subcommands)
    plot           3-panel figure, SNR / d' / sliding RP contamination vs distance, OLS fits (numpy, scipy, pandas,
                   matplotlib). Reads the shipped table unless --units is given
                                                                   -> quality_vs_distance_regressions.png/.pdf, _fits.csv
    metrics <run>  quality metrics for ONE run (needs matching spikeinterface + scikit-learn)  -> qm_<run>.csv
    table          merge metrics with Fig 4d units and distances (numpy, pandas)
                                                                   -> outputs/.../quality_vs_distance_units.csv
    all            metrics for every run (skips runs whose qm_<run>.csv exists unless --force) -> table -> plot
                   (plots from the freshly built table in outputs/, not the shipped one)

Examples
    # figure from the shipped table (seconds)
    python quality_vs_distance.py plot
    # full recompute from the analyzers (~1.5 h, set by 11208 BOTM)
    python quality_vs_distance.py all \\
        --si-python 0.101.1=/path/to/env_si0101/bin/python \\
        --si-python 0.102.1=/path/to/env_si0102/bin/python \\
        --parallel

Outputs (revision_analyses/outputs/quality_vs_distance/)
    qm_<run>.csv                          all units of the run (index = phy cluster id = analyzer unit id)
    quality_vs_distance_units.csv         one row per Fig 4d unit: distance, learnR, phi and the quality metrics
    quality_vs_distance_regressions.png/.pdf
    quality_vs_distance_regressions_fits.csv   slope (per um), 95% CI, intercept, R^2, p, n for each panel
"""
import argparse, json, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]                                     # ncaf_paper_code
SORTING = Path('/mnt/feevault/sorting_outputs')
LOC_OUT = REPO / 'revision_analyses' / 'outputs' / 'unit_location_uncertainty'
OUT = REPO / 'revision_analyses' / 'outputs' / 'quality_vs_distance'
SHIPPED_UNITS = HERE / 'quality_vs_distance_units.csv'    # precomputed 89-unit table (same layout as `table` writes)

# fig4.m: runVec / targetI (the four targeted single units); label, colour (Okabe-Ito), marker for plotting
RUNS = {
    '2024-04-27_10872_LMAN-X_nCAF_2':               (187, '10872 nCAF',    '#E69F00', 'D'),
    '2025-02-18_11208_Post-Advance_LMAN_BOTM_0':    (868, '11208 BOTM',    '#0072B2', 'o'),
    '2025-02-21_11208_Post-Advance_LMAN_nCAF_0':    (127, '11208 nCAF',    '#56B4E9', 's'),
    '2025-11-12_Yellow33_Post-Advance_LMAN_BOTM_0': (73,  'Yellow33 BOTM', '#009E73', '^'),
}
EXPECTED_UNITS = 89                                        # preprint Fig 4d

# SpikeInterface quality metrics recomputed in the `metrics` stage. rp_violation is omitted (needs numba).
QM_NAMES = ['num_spikes', 'firing_rate', 'presence_ratio', 'snr', 'isi_violation', 'sliding_rp_violation',
            'amplitude_cutoff', 'amplitude_median', 'amplitude_cv',
            'isolation_distance', 'l_ratio', 'd_prime', 'nearest_neighbor']
# Columns carried into quality_vs_distance_units.csv
QM_KEEP = ['snr', 'd_prime', 'isolation_distance', 'l_ratio', 'nn_hit_rate', 'nn_miss_rate',
           'isi_violations_ratio', 'amplitude_cutoff', 'presence_ratio', 'amplitude_median',
           'firing_rate', 'num_spikes']

# Figure panels: column, axis label, direction of goodness, number format for the slope
PANELS = [
    ('snr',          'SNR',                      'higher = better', '.2f'),
    ('d_prime',      'd′ (LDA)',                 'higher = better', '.2f'),
    ('rpViol_paper', 'Sliding RP contamination', 'lower = better',  '.4f'),
]
XMAX = 400                                                 # um, Fig 4d x-axis range


def analyzer_si_version(run):
    info = SORTING / run / 'analyzer' / 'extensions' / 'quality_metrics' / 'info.json'
    return json.loads(info.read_text())['version']


# ----------------------------------------------------------------------------------------------------------
# Stage 1: quality metrics for one run (run under the SpikeInterface version that wrote the analyzer)
# ----------------------------------------------------------------------------------------------------------
def cmd_metrics(args):
    import spikeinterface as si
    import spikeinterface.core as sic
    from spikeinterface.qualitymetrics import compute_quality_metrics
    run = args.run
    need = analyzer_si_version(run)
    if si.__version__ != need and not args.allow_version_mismatch:
        sys.exit(f'[metrics] {run}: analyzer written by spikeinterface {need}, this interpreter has {si.__version__}')
    t0 = time.time()
    sa = sic.load_sorting_analyzer(SORTING / run / 'analyzer', load_extensions=True)
    sa = sa.save_as(format='memory')                       # writable in-memory copy; the source folder is read-only
    print(f'[metrics] {run}: loaded {sa.get_num_units()} units ({time.time() - t0:.0f} s)', flush=True)
    sa.compute('principal_components', n_components=5, mode='by_channel_local', whiten=True,
               n_jobs=args.n_jobs, progress_bar=False)
    print(f'[metrics] {run}: principal components done ({time.time() - t0:.0f} s)', flush=True)
    qm = compute_quality_metrics(sa, metric_names=QM_NAMES, skip_pc_metrics=False,
                                 n_jobs=args.n_jobs, progress_bar=False)
    qm.index.name = 'unit'
    out = OUT / f'qm_{run}.csv'
    qm.to_csv(out)
    print(f'[metrics] {run}: wrote {out.name}, {qm.shape[0]} units x {qm.shape[1]} metrics ({time.time() - t0:.0f} s)')


# ----------------------------------------------------------------------------------------------------------
# Stage 2: per-unit table (Fig 4d units x distance x quality metrics)
# ----------------------------------------------------------------------------------------------------------
def cmd_table(args):
    import numpy as np, pandas as pd
    loc = pd.read_csv(LOC_OUT / 'unit_location_uncertainty.csv')
    rows = []
    for run in RUNS:
        u = pd.read_csv(LOC_OUT / f'units_{run}.csv')
        u = u[u['fig4d'].astype(str).str.lower() == 'true'].set_index('unit')
        q = pd.read_csv(OUT / f'qm_{run}.csv', index_col='unit')
        stored = pd.read_csv(SORTING / run / 'analyzer' / 'extensions' / 'quality_metrics' / 'metrics.csv', index_col=0)
        L = loc[loc['run'] == run].set_index('unit')
        if set(L.index) != set(u.index):
            sys.exit(f'[table] {run}: unit sets differ between units_<run>.csv and unit_location_uncertainty.csv')
        d = pd.DataFrame({'run': run, 'bird': run.split('_')[1], 'unit': u.index,
                          'is_target': u.index == RUNS[run][0],
                          'dist': L.loc[u.index, 'dist_to_target'].to_numpy(),
                          'learnR': u['learnR'].to_numpy(), 'phi': u['phi'].to_numpy(),
                          'rpViol_paper': u['rpViol'].to_numpy(), 'flucFrac': u['flucFrac'].to_numpy()})
        diff = np.abs(d['rpViol_paper'].to_numpy() - stored.loc[u.index, 'sliding_rp_violation'].to_numpy())
        if np.nanmax(diff) > 1e-9:
            sys.exit(f'[table] {run}: paper rpViol differs from the stored sliding_rp_violation (max {np.nanmax(diff):.3g})')
        if d['is_target'].sum() != 1:
            sys.exit(f'[table] {run}: target unit {RUNS[run][0]} not in the Fig 4d set')
        d = d.join(q[QM_KEEP], on='unit')
        rows.append(d)
    T = pd.concat(rows, ignore_index=True)
    if len(T) != EXPECTED_UNITS:
        sys.exit(f'[table] expected {EXPECTED_UNITS} Fig 4d units, found {len(T)}')
    if T[QM_KEEP].isna().any().any():
        print('[table] warning: missing metric values:\n' + T[QM_KEEP].isna().sum()[lambda s: s > 0].to_string())
    out = OUT / 'quality_vs_distance_units.csv'
    T.to_csv(out, index=False)
    print(f'[table] wrote {out.name}: {len(T)} units; paper rpViol == stored sliding_rp_violation in all runs')


# ----------------------------------------------------------------------------------------------------------
# Stage 3: figure
# ----------------------------------------------------------------------------------------------------------
def ols_fit(x, y, xgrid, level=0.95):
    """OLS y = a + b x. Returns the fit summary and the mean-response confidence band on xgrid."""
    import numpy as np
    from scipy import stats
    n = len(x)
    res = stats.linregress(x, y)
    s = np.sqrt(np.sum((y - (res.intercept + res.slope * x)) ** 2) / (n - 2))   # residual SD
    sxx = np.sum((x - x.mean()) ** 2)
    tcrit = stats.t.ppf(0.5 + level / 2, n - 2)
    fit = res.intercept + res.slope * xgrid
    half = tcrit * s * np.sqrt(1 / n + (xgrid - x.mean()) ** 2 / sxx)
    info = dict(slope=res.slope, slope_lo=res.slope - tcrit * res.stderr, slope_hi=res.slope + tcrit * res.stderr,
                intercept=res.intercept, r2=res.rvalue ** 2, p=res.pvalue, n=n)
    return info, fit, fit - half, fit + half


def cmd_plot(args):
    import numpy as np, pandas as pd
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 7,
        'xtick.labelsize': 6, 'ytick.labelsize': 6, 'legend.fontsize': 7,
        'axes.spines.top': False, 'axes.spines.right': False,
        'xtick.direction': 'out', 'ytick.direction': 'out', 'savefig.dpi': 300,
        'pdf.fonttype': 42, 'ps.fonttype': 42,
    })
    src = Path(args.units) if getattr(args, 'units', None) else SHIPPED_UNITS
    d = pd.read_csv(src)
    d['is_target'] = d['is_target'].astype(str).str.lower().eq('true')
    if len(d) != EXPECTED_UNITS or d.groupby('run')['is_target'].sum().ne(1).any():
        sys.exit(f'[plot] {src}: expected {EXPECTED_UNITS} units with one target per run')
    print(f'[plot] reading {src}')

    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9))
    xgrid = np.linspace(0, XMAX, 200)
    rows = []
    for ax, letter, (col, label, cue, fmt) in zip(axs, 'abc', PANELS):
        sub = d[['run', 'is_target', 'dist', col]].dropna()
        x, y = sub['dist'].to_numpy(float), sub[col].to_numpy(float)
        info, fit, lo, hi = ols_fit(x, y, xgrid)
        ax.fill_between(xgrid, lo, hi, color='0.5', alpha=0.2, lw=0, zorder=1)
        ax.plot(xgrid, fit, color='0.15', lw=1.0, zorder=4)
        for run, (_, rlab, colr, mk) in RUNS.items():
            r = sub[sub['run'] == run]
            nt, t = r[~r['is_target']], r[r['is_target']]
            ax.scatter(nt['dist'], nt[col], s=14, marker=mk, color=colr, alpha=0.85,
                       lw=0.3, edgecolor='white', zorder=2, label=f'{rlab} (n={len(r)})')
            ax.scatter(t['dist'], t[col], s=60, marker='*', color=colr, edgecolor='black', lw=0.6, zorder=3)
        ax.set_title(f"slope = {100 * info['slope']:{fmt}} per 100 µm\n"
                     f"95% CI [{100 * info['slope_lo']:{fmt}}, {100 * info['slope_hi']:{fmt}}]\n"
                     f"R² = {info['r2']:.3f}, p = {info['p']:.2f}", loc='right', pad=3)
        ax.set_xlim(-12, XMAX + 12)
        ax.margins(y=0.06)
        ax.set_xlabel('Distance from target (µm)')
        ax.set_ylabel(f'{label}\n({cue})')
        ax.text(-0.30, 1.22, letter, transform=ax.transAxes, fontsize=10, fontweight='bold', va='top', ha='left')
        rows.append(dict(metric=col, **info))

    h, l = axs[0].get_legend_handles_labels()
    h.append(mpl.lines.Line2D([], [], marker='*', ls='', color='0.6', markeredgecolor='k', markersize=8))
    l.append('targeted unit')
    h.append(mpl.lines.Line2D([], [], color='0.15', lw=1.0)); l.append('OLS fit ± 95% CI')
    fig.legend(h, l, loc='lower center', ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.01),
               columnspacing=0.9, handletextpad=0.3, fontsize=6)
    fig.tight_layout(rect=(0, 0.08, 1, 1), w_pad=1.5)
    stem = OUT / 'quality_vs_distance_regressions'
    for ext in ('png', 'pdf'):
        fig.savefig(f'{stem}.{ext}')
    fits = pd.DataFrame(rows)
    fits.to_csv(f'{stem}_fits.csv', index=False)
    print(f'[plot] wrote {stem.name}.png/.pdf and _fits.csv')
    print(fits.to_string(index=False, float_format=lambda v: f'{v:.4g}'))


# ----------------------------------------------------------------------------------------------------------
# Orchestration
# ----------------------------------------------------------------------------------------------------------
def cmd_all(args):
    pythons = dict(kv.split('=', 1) for kv in args.si_python)
    procs = []
    for run in RUNS:
        if (OUT / f'qm_{run}.csv').exists() and not args.force:
            print(f'[all] {run}: using existing qm_{run}.csv')
            continue
        need = analyzer_si_version(run)
        if need not in pythons:
            sys.exit(f'[all] {run} needs spikeinterface {need}; register an interpreter with --si-python {need}=/path/to/python')
        cmd = [pythons[need], str(Path(__file__).resolve()), 'metrics', run, '--n-jobs', str(args.n_jobs)]
        print('[all] ' + ' '.join(cmd), flush=True)
        procs.append((run, subprocess.Popen(cmd)))
        if not args.parallel:
            procs[-1][1].wait()
    for run, p in procs:
        if p.wait() != 0:
            sys.exit(f'[all] metrics failed for {run}')
    cmd_table(args)
    args.units = str(OUT / 'quality_vs_distance_units.csv')
    cmd_plot(args)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('metrics'); p.add_argument('run', choices=list(RUNS))
    p.add_argument('--n-jobs', type=int, default=8); p.add_argument('--allow-version-mismatch', action='store_true')
    sub.add_parser('table')
    p = sub.add_parser('plot')
    p.add_argument('--units', default=None, help=f'per-unit table (default: {SHIPPED_UNITS.name} in this folder)')
    p = sub.add_parser('all'); p.add_argument('--si-python', action='append', default=[], metavar='VERSION=PYTHON')
    p.add_argument('--n-jobs', type=int, default=8); p.add_argument('--force', action='store_true')
    p.add_argument('--parallel', action='store_true', help='compute the four runs concurrently')
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    {'metrics': cmd_metrics, 'table': cmd_table, 'plot': cmd_plot, 'all': cmd_all}[args.cmd](args)


if __name__ == '__main__':
    main()
