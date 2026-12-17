#!/usr/bin/env python
"""Uncertainty of SpikeInterface unit locations for the Fig 4d single units.

SpikeInterface localizes a unit by averaging a random subset of its waveforms (random_spikes, <= 500 per unit)
into a template and fitting a monopolar point source to the template's peak-to-peak amplitudes
(spikeinterface.postprocessing.localization_tools.compute_monopolar_triangulation). These locations are the
`unitCOM` used for the distances in Fig 4d. This script bootstraps that estimate: it resamples the stored
waveforms with replacement, re-averages them into a template, and re-runs SpikeInterface's own monopolar
triangulation, B times per unit.

Unit set = Fig 4d: units passing fig4.m's population filter
    goodUnit = flucFrac < 0.25 & rp_violation < 0.3 & ~isnan(learnR) & ~isnan(phi)   (correctBaseline = true)
that are also single units (lmanSingleUnit), in the four fig4.m runs. Expected: 89 single units (and 52
multi-units, Fig 4e), which the `select` stage checks.

Version matching: monopolar triangulation changed between SpikeInterface releases (0.101.1 recomputes a 75 um
radius sparsity; 0.102.x uses the analyzer's own sparsity), which moves locations by up to ~5 um. Each run must
therefore be bootstrapped with the SpikeInterface version that wrote its analyzer (read from
analyzer/extensions/unit_locations/info.json). The `bootstrap` stage refuses to run on a version mismatch; the
`all` stage launches each run's bootstrap with the interpreter registered for that version (--si-python).
Before bootstrapping, every unit's full-subset template is re-localized and compared with the stored location.

Stages (subcommands)
    select     Fig 4d unit filter for each run (needs numpy, scipy, pandas, mat-io)      -> units_<run>.csv
    bootstrap  template bootstrap for ONE run (needs the matching spikeinterface)         -> boot_<run>.npz
    summarize  per-unit uncertainty table + four histograms (needs numpy, pandas, matplotlib)
    all        select (if needed) -> bootstrap every run with its matching interpreter -> summarize

Example
    python unit_location_uncertainty.py all \
        --si-python 0.101.1=/path/to/env_si0101/bin/python \
        --si-python 0.102.1=/path/to/env_si0102/bin/python

Outputs (revision_analyses/outputs/unit_location_uncertainty/)
    units_<run>.csv                      all LMAN units of the run with filter metrics; column fig4d marks the set
    boot_<run>.npz                       bootstrap locations (B x 3, um) per unit, stored locations, reproduction check
    unit_location_uncertainty.csv        one row per Fig 4d unit: SDs per axis, 3D SD, z-bound fraction,
                                         distance to the run's target with bootstrap 95% CI, learning rate, phi
    unit_location_uncertainty_hist.png/.pdf   histograms of the per-unit bootstrap SD: x, y, z, 3D combined
"""
import argparse, json, os, subprocess, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]                                     # ncaf_paper_code
PRESORTED = REPO / 'presorted_data'
SORTING = Path('/mnt/feevault/sorting_outputs')
OUT = REPO / 'revision_analyses' / 'outputs' / 'unit_location_uncertainty'

# fig4.m: runVec / targetI (the four targeted single units)
RUNS = {
    '2025-02-18_11208_Post-Advance_LMAN_BOTM_0': 868,
    '2025-02-21_11208_Post-Advance_LMAN_nCAF_0': 127,
    '2025-11-12_Yellow33_Post-Advance_LMAN_BOTM_0': 73,
    '2024-04-27_10872_LMAN-X_nCAF_2': 187,
}
FLUC_LIM, RP_LIM = 0.25, 0.3                               # fig4.m flucLim, rpLim
EXPECTED_SINGLE, EXPECTED_MULTI = 89, 52                   # preprint Fig 4d / 4e
Z_BOUND = 1.0                                              # SI make_initial_guess_and_bounds: z lower bound (um)
R95_3D = 2.7954834829151074                                # sqrt(chi2.ppf(0.95, 3)), for ellipsoid semi-axes


# ----------------------------------------------------------------------------------------------------------
# Stage 1: Fig 4d unit filter (Python port of fig4.m's goodUnit; matches the paper's 89 / 52 counts)
# ----------------------------------------------------------------------------------------------------------
def smoothdata_gaussian(X, w, axis):
    """MATLAB smoothdata(X, dim, 'gaussian', w): window floor(w), sigma = w/5, truncated & renormalized at edges."""
    from scipy.ndimage import correlate1d
    n = int(np.floor(w)); sd = w / 5
    before = n // 2 if n % 2 == 0 else (n - 1) // 2
    offs = np.arange(-before, -before + n); wt = np.exp(-offs ** 2 / (2 * sd ** 2))
    num = correlate1d(X.astype(float), wt, axis=axis, mode='constant', cval=0.0, origin=0)
    shp = [1] * X.ndim; shp[axis] = X.shape[axis]
    den = correlate1d(np.ones(X.shape[axis]), wt, mode='constant', cval=0.0, origin=0).reshape(shp)
    return num / den


def movmean_even(x, k):
    """MATLAB movmean(x, k) for even k: window [k/2 before, k/2-1 after], shrinking at the ends."""
    kb, kf = k // 2, k // 2 - 1; N = len(x); c = np.r_[0, np.cumsum(x)]
    lo = np.clip(np.arange(N) - kb, 0, N); hi = np.clip(np.arange(N) + kf + 1, 0, N)
    return (c[hi] - c[lo]) / (hi - lo)


def select_run(run):
    """fr_fluctuations, learning_per_neuron, contingent_spikes, activity_noise_corr (correctBaseline=true)."""
    import pandas as pd, matio
    from scipy.stats import linregress
    M = matio.load_from_mat(str(PRESORTED / f'{run}_aligned.mat'))
    S = M['unitSigSparse']; D = S.properties['data'].tocsc()
    nT, nTr, _ = [int(x) for x in np.ravel(S.properties['ndShape'])]
    fs = float(np.ravel(M['np_fs'])[0]); trig = float(np.ravel(M['trigDelay'])[0]); cW = float(np.ravel(M['cW'])[0])
    unitNum = np.ravel(M['unitNum']).astype(int); lmanU = np.ravel(M['lmanUnits']).astype(bool)
    lmanNum = np.ravel(M['lmanNum']).astype(int); lmanSU = np.ravel(M['lmanSingleUnit']).astype(bool)
    rpv = np.ravel(M['rp_violation'])[lmanU]; isNoise = np.ravel(M['isNoise']).astype(bool)
    COM = np.asarray(M['unitCOM'])
    cT = (round((trig - cW) * fs), round(trig * fs))                     # MATLAB 1-based, inclusive
    r1, r2 = round((trig - cW - 0.01) * fs), round((trig + 0.01) * fs)
    outF = np.r_[0:r1, r2 - 1:nT]                                         # fr_fluctuations: outsideT
    a_, b_ = round((trig - cW - 0.025) * fs), round((trig + 0.025) * fs)
    outM = np.r_[0:a_, b_ - 1:nT]                                         # baseline correction: marginW
    rows = []
    for li, col in enumerate(np.where(lmanU)[0]):
        Su = D[:, [col]].toarray().reshape(nT, nTr, order='F').astype(float)
        mean_fr = Su[outF].sum(0) / (nT / fs - (0.02 + cW))
        fluc = np.std(movmean_even(mean_fr, 100), ddof=1) / mean_fr.mean()
        fr = smoothdata_gaussian(Su, 0.01 * fs, 0) * fs
        med = np.median(smoothdata_gaussian(fr, 100, 1)[outM], 0); del fr
        cnt = Su[cT[0] - 1:cT[1]].sum(0)
        with np.errstate(all='ignore'):
            relR = cnt / cW / med * med[0]; sc = cnt / med * med[0]
        if np.isnan(relR).any():
            lr = np.nan
        elif np.isinf(relR).any():
            lr = np.inf                                                   # MATLAB fit() would error; excluded below
        else:
            lr = linregress(np.arange(1, nTr + 1), relR).slope            # = fit(..., 'poly1').p1
        mm = np.array([np.median(sc[j:j + 50]) for j in range(nTr - 50)])  # movmedian [49 0], 'discard', drop last
        with np.errstate(all='ignore'):
            phi = np.corrcoef(sc[50:] - mm, (~isNoise[50:]).astype(float))[0, 1]
        u = int(lmanNum[li]); c = COM[list(unitNum).index(u)]
        rows.append(dict(run=run, unit=u, single=bool(lmanSU[li]), flucFrac=fluc, rpViol=rpv[li], learnR=lr, phi=phi,
                         com_x=c[0], com_y=c[1], com_z=c[2]))
    T = pd.DataFrame(rows)
    T['good_fig4'] = (T.flucFrac < FLUC_LIM) & (T.rpViol < RP_LIM) & np.isfinite(T.learnR) & T.phi.notna()
    T['fig4d'] = T.good_fig4 & T.single
    return T


def cmd_select(args):
    from multiprocessing import Pool
    import pandas as pd
    OUT.mkdir(parents=True, exist_ok=True)
    runs = [r for r in RUNS if args.force or not (OUT / f'units_{r}.csv').exists()]
    if runs:
        with Pool(min(len(runs), args.workers)) as p:
            for T in p.imap_unordered(select_run, runs):
                r = T.run.iloc[0]; T.to_csv(OUT / f'units_{r}.csv', index=False)
                print(f'[select] {r}: LMAN {len(T)}, Fig 4 good {int(T.good_fig4.sum())}, '
                      f'single (4d) {int(T.fig4d.sum())}, multi {int((T.good_fig4 & ~T.single).sum())}', flush=True)
    A = pd.concat([pd.read_csv(OUT / f'units_{r}.csv') for r in RUNS])
    ns, nm = int(A.fig4d.sum()), int((A.good_fig4 & ~A.single).sum())
    print(f'[select] total: {ns} single (expected {EXPECTED_SINGLE}), {nm} multi (expected {EXPECTED_MULTI})')
    if (ns, nm) != (EXPECTED_SINGLE, EXPECTED_MULTI):
        print('[select] WARNING: unit counts differ from the preprint legend', file=sys.stderr)


# ----------------------------------------------------------------------------------------------------------
# Stage 2: template bootstrap for one run (run under the SpikeInterface version that wrote its analyzer)
# ----------------------------------------------------------------------------------------------------------
def analyzer_si_version(run):
    return json.load(open(SORTING / run / 'analyzer' / 'extensions' / 'unit_locations' / 'info.json'))['version']


def cmd_bootstrap(args):
    import pandas as pd, spikeinterface, spikeinterface.core as sic
    from spikeinterface.postprocessing.localization_tools import compute_monopolar_triangulation
    run = args.run; need = analyzer_si_version(run); have = spikeinterface.__version__
    if have != need and not args.allow_version_mismatch:
        sys.exit(f'[bootstrap] {run}: analyzer written by spikeinterface {need}, but {have} is installed. '
                 f'Run with the matching version (or pass --allow-version-mismatch).')
    T = pd.read_csv(OUT / f'units_{run}.csv'); T = T[T.fig4d]
    units = T.unit.astype(int).tolist()
    sa = sic.load_sorting_analyzer(str(SORTING / run / 'analyzer'), load_extensions=True)
    we = sa.get_extension('waveforms'); te = sa.get_extension('templates')
    ul = sa.get_extension('unit_locations').get_data(); uids = list(sa.unit_ids)
    probe = sa.get_probe(); fs = sa.sampling_frequency; nb = te.nbefore
    nT, nC = te.get_data(operator='average').shape[1:]
    new_sparsity = tuple(int(x) for x in have.split('.')[:2]) >= (0, 102)

    def localize(tmpl, u):
        """tmpl: (k, nT, n_sparse_ch) templates on unit u's analyzer channels -> (k, 3) locations.
        SI >= 0.102 uses the object's own sparsity if present (as for the analyzer), so pass the analyzer's mask;
        SI 0.101 always recomputes a 75 um radius sparsity from a dense template."""
        ch = sa.sparsity.unit_id_to_channel_indices[u]; k = tmpl.shape[0]
        kw = dict(sampling_frequency=fs, nbefore=nb, is_scaled=True, channel_ids=sa.channel_ids,
                  unit_ids=np.arange(k), probe=probe)
        if new_sparsity:
            mask = np.zeros((k, nC), bool); mask[:, ch] = True
            t = sic.Templates(templates_array=tmpl.astype('float32'), sparsity_mask=mask, **kw)
        else:
            dense = np.zeros((k, nT, nC), 'float32'); dense[:, :, ch] = tmpl
            t = sic.Templates(templates_array=dense, **kw)
        return compute_monopolar_triangulation(t)

    stored = np.array([ul[uids.index(u)] for u in units])
    com = T[['com_x', 'com_y', 'com_z']].to_numpy()
    repro = np.vstack([localize(we.get_waveforms_one_unit(u).mean(0)[None], u) for u in units])
    err_repro, err_com = np.abs(repro - stored).max(), np.abs(stored - com).max()
    print(f'[bootstrap] {run}: SI {have} (analyzer {need}); max |re-localized - stored| = {err_repro:.2e} um; '
          f'max |stored - unitCOM| = {err_com:.2e} um', flush=True)
    if err_com > 1e-6:
        sys.exit('[bootstrap] stored unit_locations do not match presorted unitCOM: unit-id mapping problem')
    if err_repro > args.repro_tol:
        print(f'[bootstrap] WARNING: re-localization differs from stored by > {args.repro_tol} um', file=sys.stderr)

    rng = np.random.default_rng(args.seed); res = {}; meta = []; t0 = time.time()
    for u in units:
        w = we.get_waveforms_one_unit(u).astype('float64'); n = len(w); locs = []
        for c0 in range(0, args.B, args.chunk):
            idx = rng.integers(0, n, (min(args.chunk, args.B - c0), n))
            locs.append(localize(np.stack([w[ix].mean(0) for ix in idx]), u))
        res[f'u{u}'] = np.vstack(locs)
        meta.append(dict(unit=u, n_waveforms=n, n_sparse_ch=int(w.shape[2]), template_ptp_max=float(np.ptp(w.mean(0), axis=0).max())))
    print(f'[bootstrap] {run}: {len(units)} units x {args.B} resamples in {time.time() - t0:.0f} s', flush=True)
    np.savez(OUT / f'boot_{run}.npz', units=np.array(units), stored=stored, repro=repro, B=args.B, seed=args.seed,
             si_version=have, analyzer_si_version=need, meta=json.dumps(meta), **res)


# ----------------------------------------------------------------------------------------------------------
# Stage 3: summary table + histograms
# ----------------------------------------------------------------------------------------------------------
def cmd_summarize(args):
    import pandas as pd
    rows = []
    for run, tgt in RUNS.items():
        Z = np.load(OUT / f'boot_{run}.npz'); F = pd.read_csv(OUT / f'units_{run}.csv').set_index('unit')
        meta = {m['unit']: m for m in json.loads(str(Z['meta']))}
        units = Z['units'].tolist(); st = dict(zip(units, Z['stored']))
        if tgt not in units:
            sys.exit(f'[summarize] target {tgt} not among the Fig 4d units of {run}')
        LT = Z[f'u{tgt}']
        for u in units:
            L = Z[f'u{u}']; C = np.cov(L.T); s = st[u]
            d_boot = np.linalg.norm(L - LT, axis=1)              # independent bootstraps, paired by replicate index
            lo, hi = (0.0, 0.0) if u == tgt else np.percentile(d_boot, [2.5, 97.5])
            ax = np.sqrt(np.clip(np.linalg.eigvalsh(C), 0, None))[::-1] * R95_3D
            rows.append(dict(run=run, si_version=str(Z['si_version']), unit=u, is_target=(u == tgt),
                             n_waveforms=meta[u]['n_waveforms'], template_ptp_max_uV=meta[u]['template_ptp_max'],
                             x=s[0], y=s[1], z=s[2], sd_x=np.sqrt(C[0, 0]), sd_y=np.sqrt(C[1, 1]), sd_z=np.sqrt(C[2, 2]),
                             sd_3d=np.sqrt(np.trace(C)), z_bound_frac=float((L[:, 2] <= Z_BOUND + 1e-4).mean()),
                             ci95_semiaxis_1=ax[0], ci95_semiaxis_2=ax[1], ci95_semiaxis_3=ax[2],
                             dist_to_target=float(np.linalg.norm(s - st[tgt])), dist_ci95_lo=lo, dist_ci95_hi=hi,
                             learnR=F.loc[u, 'learnR'], phi=F.loc[u, 'phi']))
    U = pd.DataFrame(rows)
    U['z_pinned'] = U.z_bound_frac >= 0.95
    U['dist_ci95_halfwidth'] = (U.dist_ci95_hi - U.dist_ci95_lo) / 2
    U.to_csv(OUT / 'unit_location_uncertainty.csv', index=False, float_format='%.5g')

    free = ~U.z_pinned
    print(f'[summarize] {len(U)} units')
    for c in ['sd_x', 'sd_y', 'sd_3d']:
        print(f'  {c:6s} median {U[c].median():.2f}  IQR {U[c].quantile(.25):.2f}-{U[c].quantile(.75):.2f}  max {U[c].max():.2f} um')
    print(f'  sd_z   {int(U.z_pinned.sum())} units pinned at z = {Z_BOUND:g} um in >=95% of resamples; '
          f'free units ({int(free.sum())}): median {U.loc[free, "sd_z"].median():.2f}, max {U.loc[free, "sd_z"].max():.2f} um')
    hw = U.loc[~U.is_target, 'dist_ci95_halfwidth']
    print(f'  distance-to-target 95% CI half-width: median {hw.median():.2f}, max {hw.max():.2f} um')
    plot_histograms(U, OUT / 'unit_location_uncertainty_hist')


def plot_histograms(U, stem):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    plt.rcParams.update({'font.size': 7, 'axes.titlesize': 8, 'axes.labelsize': 8, 'xtick.labelsize': 6,
                         'ytick.labelsize': 6, 'axes.spines.top': False, 'axes.spines.right': False,
                         'xtick.direction': 'out', 'ytick.direction': 'out', 'pdf.fonttype': 42})
    C_FREE, C_PIN = '#3b6ea8', '#bdbdbd'
    top = max(2.8, np.ceil(U[['sd_x', 'sd_y', 'sd_z', 'sd_3d']].to_numpy().max() * 10) / 10 + 0.1)
    bins = np.arange(0, top + 1e-9, 0.1)
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.4), sharey=True)
    panels = [('sd_x', 'x (across probe)'), ('sd_y', 'y (along probe)'), ('sd_z', 'z (from probe)'), ('sd_3d', '3D combined')]
    for ax, (col, title) in zip(axs, panels):
        if col == 'sd_z':
            pin, free = U.loc[U.z_pinned, col], U.loc[~U.z_pinned, col]
            ax.hist([pin, free], bins=bins, stacked=True, color=[C_PIN, C_FREE], edgecolor='white', lw=0.3)
            med, lab = free.median(), 'median (free)'
            ax.legend([Patch(color=C_PIN), Patch(color=C_FREE)],
                      [f'pinned at z = {Z_BOUND:g} µm\n(n={len(pin)})', f'free (n={len(free)})'],
                      frameon=False, fontsize=6, loc='center right', bbox_to_anchor=(1.0, 0.62), handlelength=1)
        else:
            ax.hist(U[col], bins=bins, color=C_FREE, edgecolor='white', lw=0.3)
            med, lab = U[col].median(), 'median'
        ax.axvline(med, color='k', ls='--', lw=0.7)
        ax.text(med + 0.05, 0.97, f'{lab} {med:.2f} µm', transform=ax.get_xaxis_transform(), fontsize=6, va='top')
        ax.set_title(title, loc='left'); ax.set_xlim(0, top)
    axs[3].text(0.97, 0.55, r'$\sqrt{\sigma_x^2+\sigma_y^2+\sigma_z^2}$', transform=axs[3].transAxes, ha='right', fontsize=7)
    axs[0].set_ylabel('units')
    fig.supxlabel('bootstrap SD of unit location (µm)', fontsize=8, y=0.0)
    B = int(np.load(next(OUT.glob('boot_*.npz')))['B'])
    fig.suptitle(f'Uncertainty of SpikeInterface unit locations, {len(U)} Fig 4d single units '
                 f'(template bootstrap, {B:,} resamples of each unit\'s stored waveforms)', fontsize=8, x=0.01, ha='left', y=1.02)
    fig.subplots_adjust(wspace=0.08, bottom=0.2, top=0.86, left=0.07, right=0.99)
    for ext in ('png', 'pdf'):
        fig.savefig(f'{stem}.{ext}', dpi=300, bbox_inches='tight')
    print(f'[summarize] wrote {stem}.png/.pdf')


# ----------------------------------------------------------------------------------------------------------
# Orchestration
# ----------------------------------------------------------------------------------------------------------
def cmd_all(args):
    cmd_select(args)
    pythons = dict(kv.split('=', 1) for kv in args.si_python)
    procs = []
    for run in RUNS:
        need = analyzer_si_version(run)
        if need not in pythons:
            sys.exit(f'[all] {run} needs spikeinterface {need}; register an interpreter with --si-python {need}=/path/to/python')
        cmd = [pythons[need], str(Path(__file__).resolve()), 'bootstrap', run, '--B', str(args.B), '--seed', str(args.seed)]
        print('[all] ' + ' '.join(cmd), flush=True)
        procs.append((run, subprocess.Popen(cmd)))
        if not args.parallel:
            procs[-1][1].wait()
    for run, p in procs:
        if p.wait() != 0:
            sys.exit(f'[all] bootstrap failed for {run}')
    cmd_summarize(args)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('select'); p.add_argument('--force', action='store_true'); p.add_argument('--workers', type=int, default=4)
    p = sub.add_parser('bootstrap'); p.add_argument('run', choices=list(RUNS))
    p.add_argument('--B', type=int, default=2000); p.add_argument('--seed', type=int, default=0)
    p.add_argument('--chunk', type=int, default=250); p.add_argument('--repro-tol', type=float, default=0.05)
    p.add_argument('--allow-version-mismatch', action='store_true')
    sub.add_parser('summarize')
    p = sub.add_parser('all'); p.add_argument('--si-python', action='append', default=[], metavar='VERSION=PYTHON')
    p.add_argument('--B', type=int, default=2000); p.add_argument('--seed', type=int, default=0)
    p.add_argument('--force', action='store_true'); p.add_argument('--workers', type=int, default=4)
    p.add_argument('--parallel', action='store_true', help='bootstrap the runs concurrently')
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    {'select': cmd_select, 'bootstrap': cmd_bootstrap, 'summarize': cmd_summarize, 'all': cmd_all}[args.cmd](args)


if __name__ == '__main__':
    main()
