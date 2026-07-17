"""
build_climatology.py — Build daily climatological forcing from baseline output.

Loads daily-mean dt_q_hori and dt_q_vert from an equilibrated window of a
baseline run, computes the 360-day climatology by averaging across years for
each day of year, and writes a single-year forcing file.

Default window: years 30-40 inclusive (months 349-480), which assumes a
40-year baseline. Override with --start-year / --end-year. Year 30 should
be well past the multi-decade sea-ice equilibration timescale.

Also provides tile_climatology() to repeat that file N times with shifted
time coordinates so the interpolator can read it sequentially across a
multi-year prescribed run.

A suffix argument selects which baseline to use:
  python build_climatology.py ice         # baseline_clim_ice (1×CO₂)
  python build_climatology.py ice_2xco2   # baseline_clim_ice_2xco2

Prerequisites:
    python baseline_clim_ice.py     (or baseline_clim_ice_2xco2.py)
    must have completed through end of the chosen end-year.

Usage:
    python build_climatology.py <suffix>
    python build_climatology.py <suffix> --start-year 30 --end-year 40
    # then imported by test_clim_prescribed_ice.py for tile_climatology()
"""

import argparse
import os
import sys
import numpy as np
import xarray as xr
import netCDF4 as nc4

GFDL_DATA = os.environ['GFDL_DATA']

DEFAULT_START_YEAR = 30   # inclusive
DEFAULT_END_YEAR   = 40   # inclusive


def paths_for_suffix(suffix='ice'):
    """Return (baseline_dir, out_dir, clim_1yr) for a given suffix.

    'ice'        -> baseline_clim_ice / clim_forcing_ice  (1×CO₂)
    'ice_2xco2'  -> baseline_clim_ice_2xco2 / clim_forcing_ice_2xco2
    """
    tag = '_' + suffix
    baseline_dir = os.path.join(GFDL_DATA, 'baseline_clim' + tag)
    out_dir      = os.path.join(GFDL_DATA, 'clim_forcing' + tag)
    clim_1yr     = os.path.join(out_dir, 'q_advection_clim_1yr.nc')
    return baseline_dir, out_dir, clim_1yr


def build_daily_climatology(baseline_dir, start_year, end_year, out_path):
    """Compute day-of-year climatology of daily moisture tendencies.

    Loads q_advection_daily.nc for baseline months covering years start_year
    through end_year (inclusive), groups by day-of-year (1-360), averages
    across years, and writes a 360-record NetCDF with time axis
    0.5, 1.5, ..., 359.5 days.
    """
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    start_month = (start_year - 1) * 12 + 1
    end_month   = end_year * 12
    n_years     = end_year - start_year + 1

    print('Loading daily tendency data (years %d-%d, months %d-%d) ...' % (
        start_year, end_year, start_month, end_month))
    datasets = []
    for i in range(start_month, end_month + 1):
        path = os.path.join(baseline_dir, 'run%04d' % i, 'q_advection_daily.nc')
        datasets.append(xr.open_dataset(path, use_cftime=True)[['dt_q_hori', 'dt_q_vert']])
    ds = xr.concat(datasets, dim='time')

    print('Computing day-of-year climatology ...')
    clim = ds.groupby('time.dayofyear').mean('time')
    # clim dims: (dayofyear=360, pfull, lat, lon)

    # Use first data file as a template for spatial coordinates and variable attrs
    template_path = os.path.join(baseline_dir, 'run%04d' % start_month,
                                 'q_advection_daily.nc')
    src = nc4.Dataset(template_path, 'r')

    # Inherit calendar attribute from the source file so the interpolator
    # accepts it (the FMS interpolator validates calendar strings; hardcoding
    # 'thirty_day' fails — see ReadMe.md "Implementation notes").
    src_time = src.variables['time']
    src_cal_attrs = {a: src_time.getncattr(a) for a in src_time.ncattrs()}

    print('Writing single-year climatology to %s ...' % out_path)
    tmp = out_path + '.tmp'
    with nc4.Dataset(tmp, 'w') as dst:
        # spatial dimensions
        for name, dim in src.dimensions.items():
            if name == 'time':
                dst.createDimension('time', None)
            else:
                dst.createDimension(name, len(dim))

        # spatial coordinate variables (lat, lon, pfull, phalf, pk, bk, …)
        for name, var in src.variables.items():
            if name in ('time', 'time_bounds', 'dt_q_hori', 'dt_q_vert'):
                continue
            out = dst.createVariable(name, var.datatype, var.dimensions)
            out.setncatts({a: var.getncattr(a) for a in var.ncattrs()})
            out[:] = var[:]

        # time axis: day-of-year midpoints so the interpolator brackets correctly.
        # Calendar/units inherited from source file to satisfy the interpolator.
        t = dst.createVariable('time', 'f8', ('time',))
        t.setncatts(src_cal_attrs)
        t[:] = np.arange(0.5, 360.0, 1.0)

        # tendency fields
        for field in ('dt_q_hori', 'dt_q_vert'):
            src_var = src.variables[field]
            out = dst.createVariable(field, 'f4', src_var.dimensions)
            out.setncatts({a: src_var.getncattr(a) for a in src_var.ncattrs()})
            out[:] = clim[field].values   # (dayofyear, pfull, lat, lon)

    src.close()
    os.replace(tmp, out_path)
    print('  360 day-of-year records (averaged over %d years)' % n_years)


def corrected_path(p):
    """a/b/c.nc -> a/b/c_corrected.nc"""
    base, ext = os.path.splitext(p)
    return base + '_corrected' + ext


def correct_climatology(in_path, out_path):
    """Subtract the volume-weighted global mean of dt_q_hori uniformly from every
    level at every time slice; write the result to a new file.

    Ensures the prescribed HORIZONTAL forcing injects zero net global moisture
    (the "B2" interpretation of the Graversen & Langen correction: subtract the
    volume-mean from ALL levels, not just the lowest — Isca's even_sigma layers
    have ~equal mass, so a lowest-level-only correction removes only ~3% of the
    column integral). Needed for horizontal-only prescription, where dt_q_vert is
    model-computed and so doesn't cancel dt_q_hori's residual (for full hori+vert
    prescription the total residual cancels and this correction is negligible).
    Only dt_q_hori is modified.
    """
    print('Correcting %s -> %s' % (in_path, out_path))
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    src = nc4.Dataset(in_path, 'r')
    lat = src.variables['lat'][:]
    w   = np.cos(np.deg2rad(lat))
    w   = w / w.sum()

    if 'phalf' in src.variables:
        phalf  = src.variables['phalf'][:]
        dp_ref = np.abs(phalf[1:] - phalf[:-1])
    elif 'pfull' in src.variables:
        pfull  = src.variables['pfull'][:]
        dp_ref = np.abs(np.gradient(pfull))
    else:
        src.close()
        raise RuntimeError('Need pfull or phalf to compute mass weighting.')

    dt_q_hori = src.variables['dt_q_hori'][:].copy()        # (time, pfull, lat, lon)
    nlon = dt_q_hori.shape[-1]

    area_mean = (dt_q_hori * w[None, None, :, None]).sum(axis=(-2, -1)) / nlon
    vol_mean  = (area_mean * dp_ref[None, :]).sum(axis=-1) / dp_ref.sum()
    print('  volume-mean before correction: |mean|=%.3e  |max|=%.3e' % (
        float(np.abs(vol_mean).mean()), float(np.abs(vol_mean).max())))

    dt_q_hori -= vol_mean[:, None, None, None]

    tmp = out_path + '.tmp'
    with nc4.Dataset(tmp, 'w') as dst:
        dst.setncatts({a: src.getncattr(a) for a in src.ncattrs()})
        for name, dim in src.dimensions.items():
            dst.createDimension(name, None if dim.isunlimited() else len(dim))
        for name, var in src.variables.items():
            out = dst.createVariable(name, var.datatype, var.dimensions)
            out.setncatts({a: var.getncattr(a) for a in var.ncattrs()})
            out[:] = dt_q_hori if name == 'dt_q_hori' else var[:]
    src.close()
    os.replace(tmp, out_path)
    print('  written.')


def tile_climatology(clim_path, out_path, n_years, start_year):
    """Repeat a single-year climatology to cover a multi-year prescribed run.

    The output time axis uses absolute model days (days since 0001-01-01) so
    the interpolator can find the right record at any point during the run.

    clim_path:  path to the single-year 360-record climatology file
    out_path:   path for the tiled output file
    n_years:    number of prescribed years to cover
    start_year: first model year of the prescribed run (e.g. 2 if branching
                from the year-1 restart)
    """
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    src = nc4.Dataset(clim_path, 'r')
    base_time = src.variables['time'][:]   # 0.5, 1.5, ..., 359.5

    # Absolute time for each year: offset by (start_year - 1 + yr) * 360 days
    all_time = np.concatenate([
        base_time + (start_year - 1 + yr) * 360
        for yr in range(n_years)
    ])

    tmp = out_path + '.tmp'
    print('Tiling climatology: %d years (model years %d-%d) -> %s ...' % (
        n_years, start_year, start_year + n_years - 1, out_path))

    with nc4.Dataset(tmp, 'w') as dst:
        dst.setncatts({a: src.getncattr(a) for a in src.ncattrs()})
        for name, dim in src.dimensions.items():
            dst.createDimension(name, None if dim.isunlimited() else len(dim))

        for name, var in src.variables.items():
            out = dst.createVariable(name, var.datatype, var.dimensions)
            out.setncatts({a: var.getncattr(a) for a in var.ncattrs()})
            if 'time' not in var.dimensions:
                out[:] = var[:]

        dst.variables['time'][:] = all_time

        for field in ('dt_q_hori', 'dt_q_vert'):
            data = src.variables[field][:]          # (360, pfull, lat, lon)
            tiled = np.tile(data, (n_years,) + (1,) * (data.ndim - 1))
            dst.variables[field][:] = tiled

    src.close()
    os.replace(tmp, out_path)
    print('  %d records written (%d years x 360 days)' % (360 * n_years, n_years))
    return out_path


if __name__ == '__main__':
    p = argparse.ArgumentParser(description='Build daily climatological forcing.')
    p.add_argument('suffix', help='ice | ice_2xco2 (selects baseline experiment)')
    p.add_argument('--start-year', type=int, default=DEFAULT_START_YEAR,
                   help='first baseline year to include (inclusive, default %d)' % DEFAULT_START_YEAR)
    p.add_argument('--end-year', type=int, default=DEFAULT_END_YEAR,
                   help='last baseline year to include (inclusive, default %d)' % DEFAULT_END_YEAR)
    args = p.parse_args()

    suffix     = args.suffix
    start_year = args.start_year
    end_year   = args.end_year
    baseline_dir, out_dir, clim_1yr = paths_for_suffix(suffix)

    start_month = (start_year - 1) * 12 + 1
    end_month   = end_year * 12
    missing = [p for p in [
        os.path.join(baseline_dir, 'run%04d' % i, 'q_advection_daily.nc')
        for i in range(start_month, end_month + 1)
    ] if not os.path.exists(p)]

    if missing:
        which = 'baseline_clim_ice_2xco2.py' if suffix == 'ice_2xco2' else 'baseline_clim_ice.py'
        print('ERROR: %d baseline files missing. Run %s first.' % (len(missing), which))
        print('  First missing: %s' % missing[0])
        raise SystemExit(1)

    build_daily_climatology(baseline_dir, start_year, end_year, clim_1yr)
    print('\nSingle-year climatology written to %s' % clim_1yr)
    next_script = ('test_clim_prescribed_ice_2xco2.py' if suffix == 'ice_2xco2'
                   else 'test_clim_prescribed_ice.py')
    print('Next step: python %s' % next_script)
