"""
build_climatology.py — Build daily climatological forcing from baseline output.

Loads daily-mean dt_q_hori and dt_q_vert from a baseline run (years 2-5,
skipping year 1 as spin-up), computes the 360-day climatology by averaging
across years for each day of year, and writes a single-year forcing file.

Also provides tile_climatology() to repeat that file N times with shifted
time coordinates so the interpolator can read it sequentially across a
multi-year prescribed run.

A suffix argument selects which baseline to use:
  python build_climatology.py A_v4

Prerequisites:
    python MiMA_sBM_A_v4.py

Usage:
    python build_climatology.py <suffix>
"""

import os
import sys
import numpy as np
import xarray as xr
import netCDF4 as nc4

GFDL_DATA = os.environ['GFDL_DATA']

N_MONTHS_TOTAL = 12*70   # total months in baseline
SKIP_MONTHS    = 12*30   # skip year (spin-up) ; average years "N_MONTHS_TOTAL-SKIP_MONTHS"


def paths_for_suffix(suffix='ice'):
    """Return (baseline_dir, out_dir, clim_1yr) for a given suffix.

    'ice'        -> baseline_clim_ice / clim_forcing_ice  (1×CO₂)
    'ice_2xco2'  -> baseline_clim_ice_2xco2 / clim_forcing_ice_2xco2
    """
    tag = '_' + suffix
    baseline_dir = os.path.join(GFDL_DATA, 'MiMA_sBM' + tag)
    out_dir      = os.path.join(GFDL_DATA, 'clim_forcing_MiMA_sBM' + tag)
    clim_1yr     = os.path.join(out_dir, 'daily_clim_1yr.nc')
    return baseline_dir, out_dir, clim_1yr


def build_daily_climatology(baseline_dir, n_months, skip_months, out_path):
    """Compute day-of-year climatology of daily moisture tendencies.

    Loads q_advection_daily.nc for months skip_months+1 through n_months,
    groups by day-of-year (1-360), averages across years, and writes a
    360-record NetCDF with time axis 0.5, 1.5, ..., 359.5 days.
    """
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    print('Loading daily tendency data (months %d-%d) ...' % (skip_months + 1, n_months))
    datasets = []
    for i in range(skip_months + 1, n_months + 1):
        path = os.path.join(baseline_dir, 'run%04d' % i, 'atmos_daily.nc')
        datasets.append(xr.open_dataset(path, use_cftime=True)[['dt_q_hori', 'dt_q_vert', 't_surf', 'h_ice', 'albedo']])
    ds = xr.concat(datasets, dim='time')

    print('Computing day-of-year climatology ...')
    clim = ds.groupby('time.dayofyear').mean('time')
    # clim dims: (dayofyear=360, pfull, lat, lon)

    # Use first data file as a template for spatial coordinates and variable attrs
    template_path = os.path.join(baseline_dir, 'run%04d' % (skip_months + 1), 'atmos_daily.nc')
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
            if name in ('time', 'time_bounds', 'dt_q_hori', 'dt_q_vert', 't_surf', 'h_ice', 'albedo'):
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
        for field in ('dt_q_hori', 'dt_q_vert', 't_surf', 'h_ice', 'albedo'):
            src_var = src.variables[field]
            out = dst.createVariable(field, 'f4', src_var.dimensions)
            out.setncatts({a: src_var.getncattr(a) for a in src_var.ncattrs()})
            out[:] = clim[field].values   # (dayofyear, pfull, lat, lon)

    src.close()
    os.replace(tmp, out_path)
    n_years_averaged = (n_months - skip_months) // 12
    print('  360 day-of-year records (averaged over %d years)' % n_years_averaged)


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
    base_time = src.variables['time'][:] + 360*(70-1)   # 0.5, 1.5, ..., 359.5

    # Absolute time for each year: offset by (start_year - 1 + yr) * 360 days
    all_time = np.concatenate([
        base_time + (start_year - 1 + yr) * 360
        for yr in range(n_years)
    ])

    tmp = out_path + '.tmp'
    print('Tiling climatology: %d years (model years %d-%d) -> %s ...' % ( n_years, start_year, start_year + n_years - 1, out_path))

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

        for field in ('dt_q_hori', 'dt_q_vert', 't_surf', 'h_ice', 'albedo'):
            data = src.variables[field][:]          # (360, pfull, lat, lon)
            tiled = np.tile(data, (n_years,) + (1,) * (data.ndim - 1))
            dst.variables[field][:] = tiled

    src.close()
    os.replace(tmp, out_path)
    print('  %d records written (%d years x 360 days)' % (360 * n_years, n_years))
    return out_path


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print('Usage: python build_climatology.py <suffix>')
#        print('  suffix = "ice"        -> from baseline_clim_ice')
#        print('  suffix = "ice_2xco2"  -> from baseline_clim_ice_2xco2')
        raise SystemExit(1)

    suffix = sys.argv[1]
    baseline_dir, out_dir, clim_1yr = paths_for_suffix(suffix)

    missing = [p for p in [
        os.path.join(baseline_dir, 'run%04d' % i, 'atmos_daily.nc')
        for i in range(SKIP_MONTHS + 1, N_MONTHS_TOTAL + 1)
    ] if not os.path.exists(p)]

#    if missing:
#        which = 'baseline_clim_ice_2xco2.py' if suffix == 'ice_2xco2' else 'baseline_clim_ice.py'
#        print('ERROR: %d baseline files missing. Run %s first.' % (len(missing), which))
#        print('  First missing: %s' % missing[0])
#        raise SystemExit(1)

    build_daily_climatology(baseline_dir, N_MONTHS_TOTAL, SKIP_MONTHS, clim_1yr)
    print('\nSingle-year climatology written to %s' % clim_1yr)

    # Tile climatology with a 1-year buffer on each side so the interpolator always has bracketing records.
    FORCING_FILE = os.path.join( out_dir , 'daily_clim_tiled.nc')
    n_years_run = N_MONTHS_TOTAL // 12
    tile_climatology( clim_1yr , FORCING_FILE, n_years=n_years_run + 2, start_year=1) #####



