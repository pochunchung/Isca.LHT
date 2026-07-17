"""
analyze_symmetry.py — Quantitative test of the prescribed-Q symmetry argument.

The symmetry argument: bias in the prescribed-Q methodology cancels in the
diagnosed climate response, so

  true_response       = free_2x        - free_1x
  diagnosed_response  = prescribed_2x  - prescribed_1x
  contamination       = diagnosed - true = error_2x - error_1x

If error_2x and error_1x are similar (in both global mean and spatial
pattern), contamination is small relative to the true response, and the
prescribed-Q methodology faithfully captures the climate response.

Targets the four-run setup:
  baseline_clim_ice         (40-yr free 1xCO2 baseline)
  baseline_clim_ice_2xco2   (40-yr free 2xCO2 baseline)
  presc_1x                  (40-yr full-prescription, branched from baseline year 40)
  presc_2x                  (40-yr full-prescription, branched from baseline year 40)

The comparison window is the last `window` months of each run (default 120 =
10 yrs, capped at the shortest run's length — auto-detected, so runs of
different lengths can be compared, e.g. 480-mo baselines vs 118-mo synoptic).

The 1x/2x prescribed runs default to presc_1x/presc_2x but can be pointed at
any prescription with --exp-1x/--exp-2x, so the same symmetry diagnostic serves
the climatological presc runs and the synoptic runs head-to-head.

Outputs four figures (suffix them with --tag to avoid overwriting):
  equilibration_tsurf.png — global-mean t_surf vs. time for all four runs;
                            trend per decade printed for each run to flag drift
  symmetry_surface.png    — error_1x, error_2x, true response, contamination
                            as lat/lon maps for t_surf and precip
  symmetry_surface_zm.png — zonal-mean profiles for t_surf and precip
  symmetry_zonal.png      — lev/lat maps for atmospheric temperature and
                            specific humidity

Also prints, for each variable: global means, RMS, contamination/signal ratio,
pattern corr(err_1x, err_2x), and pattern corr(diagnosed, true).

Usage:
    python analyze_symmetry.py                       # climatological presc (default)
    python analyze_symmetry.py --exp-1x synoptic_ice --exp-2x synoptic_ice_2xco2 \\
                               --tag synoptic         # synoptic, separate output files
"""

import os
import argparse
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt

from data_roots import data_roots, find_exp, add_data_root_arg

WINDOW_MONTHS = 120   # default last-N-months window; capped by run length, set via --window

# Default experiment names. Override with --exp-1x/--exp-2x to compare a
# different prescription, e.g. --exp-1x synoptic_ice --exp-2x synoptic_ice_2xco2.
DEFAULT_FREE_1X = 'baseline_clim_ice'
DEFAULT_FREE_2X = 'baseline_clim_ice_2xco2'
DEFAULT_EXP_1X  = 'presc_1x'
DEFAULT_EXP_2X  = 'presc_2x'

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT_EQUIL     = os.path.join(_HERE, 'equilibration_tsurf.png')
OUT_TS_PRECIP = os.path.join(_HERE, 'symmetry_surface.png')
OUT_ZONAL     = os.path.join(_HERE, 'symmetry_zonal.png')
OUT_SURF_ZM   = os.path.join(_HERE, 'symmetry_surface_zm.png')


# ── Data loading ───────────────────────────────────────────────────────────────
def load_monthly(data_dir, var, start_month, end_month):
    """Load a single variable across runs [start_month, end_month] inclusive."""
    datasets = []
    for i in range(start_month, end_month + 1):
        path = os.path.join(data_dir, 'run%04d' % i, 'atmos_monthly.nc')
        datasets.append(xr.open_dataset(path, use_cftime=True)[var])
    return xr.concat(datasets, dim='time')


def load_run(data_dir, start_month, end_month):
    """Load the four fields used in symmetry analysis for the given run window."""
    print('Loading %s (months %d-%d) ...' % (
        os.path.basename(data_dir), start_month, end_month))
    return {
        't_surf': load_monthly(data_dir, 't_surf',        start_month, end_month).values,
        'precip': load_monthly(data_dir, 'precipitation', start_month, end_month).values,
        'temp':   load_monthly(data_dir, 'temp',          start_month, end_month).values,
        'sphum':  load_monthly(data_dir, 'sphum',         start_month, end_month).values,
    }


def available_months(data_dir):
    """Number of consecutive run<NNNN>/atmos_monthly.nc files present from run0001."""
    n = 0
    while os.path.exists(os.path.join(data_dir, 'run%04d' % (n + 1), 'atmos_monthly.nc')):
        n += 1
    return n


# ── Weighted statistics ────────────────────────────────────────────────────────
def area_weights(lat_deg):
    w = np.cos(np.deg2rad(lat_deg))
    return w / w.sum()


def weighted_mean_2d(field, lat):
    w = area_weights(lat)
    nlon = field.shape[-1]
    if field.ndim == 2:
        return (field * w[:, None]).sum() / nlon
    return (field * w[None, :, None]).sum(axis=(-2, -1)) / nlon


def weighted_rms_2d(field, lat):
    return np.sqrt(weighted_mean_2d(field**2, lat))


def weighted_corr_2d(a, b, lat):
    am = weighted_mean_2d(a, lat)
    bm = weighted_mean_2d(b, lat)
    cov = weighted_mean_2d((a - am) * (b - bm), lat)
    sa  = np.sqrt(weighted_mean_2d((a - am)**2, lat))
    sb  = np.sqrt(weighted_mean_2d((b - bm)**2, lat))
    return cov / (sa * sb)


def weighted_mean_1d(field, lat):
    w = area_weights(lat)
    return (field * w).sum()


def weighted_rms_1d(field, lat):
    return np.sqrt(weighted_mean_1d(field**2, lat))


def weighted_corr_1d(a, b, lat):
    am = weighted_mean_1d(a, lat)
    bm = weighted_mean_1d(b, lat)
    cov = weighted_mean_1d((a - am) * (b - bm), lat)
    sa  = np.sqrt(weighted_mean_1d((a - am)**2, lat))
    sb  = np.sqrt(weighted_mean_1d((b - bm)**2, lat))
    return cov / (sa * sb)


def weighted_rms_zm(field, lat):
    """RMS of a (lev, lat) zonal-mean field, lat-weighted, lev-mean."""
    w = area_weights(lat)
    return np.sqrt(((field**2) * w[None, :]).sum(axis=-1).mean())


def weighted_corr_zm(a, b, lat):
    """Correlation between two (lev, lat) zonal-mean fields."""
    w = np.broadcast_to(area_weights(lat)[None, :], a.shape).flatten()
    af, bf = a.flatten(), b.flatten()
    am = np.average(af, weights=w)
    bm = np.average(bf, weights=w)
    cov = np.average((af - am) * (bf - bm), weights=w)
    sa  = np.sqrt(np.average((af - am)**2, weights=w))
    sb  = np.sqrt(np.average((bf - bm)**2, weights=w))
    return cov / (sa * sb)


def equilibration_plot(lat, runs, window):
    """Plot global-mean t_surf vs. time for all runs to assess whether the
    last-`window`-month comparison window is in an equilibrated regime. `runs`
    is a list of (label, data_dir, n_months, color, linestyle)."""
    print('Loading t_surf timeseries for equilibration check ...')
    fig, ax = plt.subplots(figsize=(10, 5))
    print('\nMean +/- std of global-mean t_surf in the last %d months:' % window)
    for label, d, navail, color, ls in runs:
        ts = load_monthly(d, 't_surf', 1, navail).values     # (time, lat, lon)
        s = weighted_mean_2d(ts, lat)                        # (time,)
        ax.plot(np.arange(1, navail + 1), s, linewidth=1.0,
                color=color, linestyle=ls, label=label)
        win = s[-window:]
        slope = np.polyfit(np.arange(len(win)), win, 1)[0] * 120.
        print('  %-22s mean = %7.3f K   std = %5.3f K   trend = %+.3f K/decade' % (
            label, float(win.mean()), float(win.std()), float(slope)))
    ax.set_xlabel('Run index (month)')
    ax.set_ylabel('Global-mean t_surf (K)')
    ax.set_title('Equilibration check — global-mean surface temperature\n'
                 '(comparison = last %d months of each run)' % window)
    ax.grid(True, alpha=0.3)
    ax.legend(loc='best', fontsize=9)
    plt.tight_layout()
    fig.savefig(OUT_EQUIL, dpi=150)
    print('  Saved %s' % OUT_EQUIL)


def main():
    global OUT_EQUIL, OUT_TS_PRECIP, OUT_ZONAL, OUT_SURF_ZM
    ap = argparse.ArgumentParser(description='prescribed-Q symmetry analysis')
    ap.add_argument('--free-1x', default=DEFAULT_FREE_1X)
    ap.add_argument('--free-2x', default=DEFAULT_FREE_2X)
    ap.add_argument('--exp-1x',  default=DEFAULT_EXP_1X,
                    help='1xCO2 prescribed/test run (e.g. presc_1x or synoptic_ice)')
    ap.add_argument('--exp-2x',  default=DEFAULT_EXP_2X,
                    help='2xCO2 prescribed/test run (e.g. presc_2x or synoptic_ice_2xco2)')
    ap.add_argument('--window', type=int, default=WINDOW_MONTHS,
                    help='last-N-months comparison window (capped by shortest run)')
    ap.add_argument('--tag', default='',
                    help='suffix for output png filenames (e.g. synoptic)')
    add_data_root_arg(ap)
    args = ap.parse_args()

    roots = data_roots(args.data_root)
    req = 'run0001/atmos_monthly.nc'   # require real output → skip hollow (symlink-only) dirs
    free_1x_dir = find_exp(args.free_1x, roots, require=req)
    free_2x_dir = find_exp(args.free_2x, roots, require=req)
    exp_1x_dir  = find_exp(args.exp_1x,  roots, require=req)
    exp_2x_dir  = find_exp(args.exp_2x,  roots, require=req)

    if args.tag:
        sfx = '_' + args.tag
        OUT_EQUIL     = OUT_EQUIL.replace('.png', sfx + '.png')
        OUT_TS_PRECIP = OUT_TS_PRECIP.replace('.png', sfx + '.png')
        OUT_ZONAL     = OUT_ZONAL.replace('.png', sfx + '.png')
        OUT_SURF_ZM   = OUT_SURF_ZM.replace('.png', sfx + '.png')

    # Common comparison window = last min(--window, shortest run) months of each.
    dirs  = [free_1x_dir, free_2x_dir, exp_1x_dir, exp_2x_dir]
    avail = {d: available_months(d) for d in dirs}
    for d, n in avail.items():
        if n == 0:
            raise SystemExit('No run<NNNN>/atmos_monthly.nc found under %s' % d)
    window = min(args.window, min(avail.values()))
    print('Comparison window: last %d months of each run.' % window)
    for tag, d in [('free_1x', free_1x_dir), ('free_2x', free_2x_dir),
                   ('exp_1x',  exp_1x_dir),  ('exp_2x',  exp_2x_dir)]:
        print('  %-8s %-22s (%d mo)' % (tag, os.path.basename(d), avail[d]))

    coord_ds = xr.open_dataset(
        os.path.join(free_1x_dir, 'run0001', 'atmos_monthly.nc'), use_cftime=True)
    lat   = coord_ds['lat'].values
    lon   = coord_ds['lon'].values
    pfull = coord_ds['pfull'].values   # hPa

    equilibration_plot(lat, [
        (os.path.basename(free_1x_dir), free_1x_dir, avail[free_1x_dir], 'tab:blue', '-'),
        (os.path.basename(free_2x_dir), free_2x_dir, avail[free_2x_dir], 'tab:red',  '-'),
        (os.path.basename(exp_1x_dir),  exp_1x_dir,  avail[exp_1x_dir],  'tab:blue', '--'),
        (os.path.basename(exp_2x_dir),  exp_2x_dir,  avail[exp_2x_dir],  'tab:red',  '--'),
    ], window)

    # ── Comparison window (last `window` months of EACH run) ──────────────────
    def win(d):
        n = avail[d]
        return load_run(d, n - window + 1, n)

    free_1x   = win(free_1x_dir)
    free_2x   = win(free_2x_dir)
    prescr_1x = win(exp_1x_dir)
    prescr_2x = win(exp_2x_dir)

    def tm(d, k):
        return d[k].mean(axis=0)

    def zm(d, k):
        return d[k].mean(axis=(0, -1))

    print('\n' + '=' * 72)
    print('Symmetry analysis')
    print('=' * 72)

    # ── Surface fields: t_surf and precip (lat, lon) ─────────────────────────
    surface_specs = [
        ('t_surf', 'Surface temperature', 'K',      1.0,    tm),
        ('precip', 'Precipitation',       'mm/day', 86400., tm),
    ]

    fig1, axes = plt.subplots(len(surface_specs), 4, figsize=(18, 4*len(surface_specs)))
    fig1.suptitle('Symmetry test — surface fields', fontsize=12)

    for row, (var, title, units, scale, mean_fn) in enumerate(surface_specs):
        f1 = mean_fn(free_1x,   var) * scale
        f2 = mean_fn(free_2x,   var) * scale
        p1 = mean_fn(prescr_1x, var) * scale
        p2 = mean_fn(prescr_2x, var) * scale

        err_1x        = p1 - f1
        err_2x        = p2 - f2
        true_resp     = f2 - f1
        diag_resp     = p2 - p1
        contamination = diag_resp - true_resp

        rms_e1   = weighted_rms_2d(err_1x,        lat)
        rms_e2   = weighted_rms_2d(err_2x,        lat)
        rms_true = weighted_rms_2d(true_resp,     lat)
        rms_cont = weighted_rms_2d(contamination, lat)
        corr_ee  = weighted_corr_2d(err_1x, err_2x, lat)
        corr_dt  = weighted_corr_2d(diag_resp, true_resp, lat)

        print('\n--- %s ---' % title)
        print('  global-mean err_1x = %+.3f %s   err_2x = %+.3f %s' % (
            weighted_mean_2d(err_1x, lat), units, weighted_mean_2d(err_2x, lat), units))
        print('  global-mean true   = %+.3f %s   diag   = %+.3f %s' % (
            weighted_mean_2d(true_resp, lat), units, weighted_mean_2d(diag_resp, lat), units))
        print('  RMS contamination     = %.3f %s' % (rms_cont, units))
        print('  RMS true_response     = %.3f %s' % (rms_true, units))
        print('  contamination/signal  = %.3f' % (rms_cont / rms_true))
        print('  pattern corr (err_1x, err_2x)   = %+.3f' % corr_ee)
        print('  pattern corr (diagnosed, true)  = %+.3f' % corr_dt)

        for col, (data, label) in enumerate([
                (err_1x,        'error_1x'),
                (err_2x,        'error_2x'),
                (true_resp,     'true response'),
                (contamination, 'contamination')]):
            ax = axes[row, col]
            vmax = float(np.nanmax(np.abs(data)))
            im = ax.pcolormesh(lon, lat, data, cmap='RdBu_r', shading='auto',
                               vmin=-vmax, vmax=vmax)
            plt.colorbar(im, ax=ax, label=units, shrink=0.8)
            ax.set_title('%s\n%s' % (title, label), fontsize=9)
            if col == 0:
                ax.set_ylabel('Latitude')

    plt.tight_layout()
    fig1.savefig(OUT_TS_PRECIP, dpi=150)
    print('\n  Saved %s' % OUT_TS_PRECIP)

    # ── Zonal-mean profiles for surface fields ───────────────────────────────
    print('\n--- Zonal-mean diagnostic for surface fields ---')

    fig3, axes = plt.subplots(len(surface_specs), 1, figsize=(8, 4*len(surface_specs)))
    if len(surface_specs) == 1:
        axes = [axes]
    fig3.suptitle('Symmetry test — zonal-mean of surface fields', fontsize=12)

    for row, (var, title, units, scale, mean_fn) in enumerate(surface_specs):
        f1 = mean_fn(free_1x,   var).mean(axis=-1) * scale
        f2 = mean_fn(free_2x,   var).mean(axis=-1) * scale
        p1 = mean_fn(prescr_1x, var).mean(axis=-1) * scale
        p2 = mean_fn(prescr_2x, var).mean(axis=-1) * scale

        err_1x        = p1 - f1
        err_2x        = p2 - f2
        true_resp     = f2 - f1
        diag_resp     = p2 - p1
        contamination = diag_resp - true_resp

        rms_true = weighted_rms_1d(true_resp,     lat)
        rms_cont = weighted_rms_1d(contamination, lat)
        corr_ee  = weighted_corr_1d(err_1x, err_2x, lat)
        corr_dt  = weighted_corr_1d(diag_resp, true_resp, lat)

        print('\n  %s (zonal mean):' % title)
        print('    contamination/signal             = %.3f' % (rms_cont / rms_true))
        print('    pattern corr (err_1x, err_2x)    = %+.3f' % corr_ee)
        print('    pattern corr (diagnosed, true)   = %+.3f' % corr_dt)

        ax = axes[row]
        ax.plot(lat, err_1x,    color='tab:red',  label='error_1x', linewidth=1.5)
        ax.plot(lat, err_2x,    color='tab:blue', label='error_2x', linewidth=1.5)
        ax.plot(lat, true_resp, color='k',        label='true response', linewidth=2)
        ax.plot(lat, diag_resp, color='tab:gray', label='diagnosed response',
                linestyle='--', linewidth=1.5)
        ax.axhline(0, color='k', linewidth=0.5)
        ax.set_title('%s — zonal mean' % title)
        ax.set_xlabel('Latitude')
        ax.set_ylabel('%s (%s)' % (var, units))
        ax.set_xlim(-90, 90)
        ax.grid(True, alpha=0.3)
        if row == 0:
            ax.legend(fontsize=9, loc='best')

    plt.tight_layout()
    fig3.savefig(OUT_SURF_ZM, dpi=150)
    print('\n  Saved %s' % OUT_SURF_ZM)

    # ── Zonal-mean atmospheric fields: temp and sphum (lev, lat) ─────────────
    zonal_specs = [
        ('temp',  'Atmospheric temperature', 'K',           1.0, zm),
        ('sphum', 'Specific humidity',       '×10⁻⁶ kg/kg', 1e6, zm),
    ]

    fig2, axes = plt.subplots(len(zonal_specs), 4, figsize=(18, 4*len(zonal_specs)))
    fig2.suptitle('Symmetry test — zonal-mean atmospheric fields', fontsize=12)

    for row, (var, title, units, scale, mean_fn) in enumerate(zonal_specs):
        f1 = mean_fn(free_1x,   var) * scale
        f2 = mean_fn(free_2x,   var) * scale
        p1 = mean_fn(prescr_1x, var) * scale
        p2 = mean_fn(prescr_2x, var) * scale

        err_1x        = p1 - f1
        err_2x        = p2 - f2
        true_resp     = f2 - f1
        diag_resp     = p2 - p1
        contamination = diag_resp - true_resp

        rms_true = weighted_rms_zm(true_resp,     lat)
        rms_cont = weighted_rms_zm(contamination, lat)
        corr_ee  = weighted_corr_zm(err_1x, err_2x, lat)
        corr_dt  = weighted_corr_zm(diag_resp, true_resp, lat)

        print('\n--- %s (zonal mean) ---' % title)
        print('    contamination/signal             = %.3f' % (rms_cont / rms_true))
        print('    pattern corr (err_1x, err_2x)    = %+.3f' % corr_ee)
        print('    pattern corr (diagnosed, true)   = %+.3f' % corr_dt)

        for col, (data, label) in enumerate([
                (err_1x,        'error_1x'),
                (err_2x,        'error_2x'),
                (true_resp,     'true response'),
                (contamination, 'contamination')]):
            ax = axes[row, col]
            vmax = float(np.nanmax(np.abs(data)))
            im = ax.pcolormesh(lat, pfull, data, cmap='RdBu_r', shading='auto',
                               vmin=-vmax, vmax=vmax)
            plt.colorbar(im, ax=ax, label=units, shrink=0.8)
            ax.invert_yaxis()
            ax.set_title('%s\n%s' % (title, label), fontsize=9)
            if col == 0:
                ax.set_ylabel('Pressure (hPa)')
            ax.set_xlabel('Latitude')

    plt.tight_layout()
    fig2.savefig(OUT_ZONAL, dpi=150)
    print('\n  Saved %s' % OUT_ZONAL)

    print('\n' + '=' * 72)
    print('Interpretation guide:')
    print('  contamination/signal < ~0.2          -> symmetry holds well')
    print('  pattern corr (err_1x, err_2x) > ~0.7 -> bias has same shape in both runs')
    print('  pattern corr (diagnosed, true) > 0.9 -> diagnosed response is faithful')
    print('=' * 72)
    plt.show()


if __name__ == '__main__':
    main()
