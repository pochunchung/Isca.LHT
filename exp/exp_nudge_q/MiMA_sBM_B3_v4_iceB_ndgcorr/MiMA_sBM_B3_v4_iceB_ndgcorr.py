"""
test_clim_prescribed_ice.py — Prescribed-Q with daily climatological forcing
and thermodynamic sea ice.

Branches from the baseline_clim_ice year-1 restart (res0012.tar.gz) and runs
for 48 months prescribing the daily climatological moisture tendencies built
by build_climatology.py from baseline_clim_ice years 2-5.

This is the production methodology: full prescription of both horizontal and
vertical moisture advection, with sea ice on, branched from a free baseline.
Compare to baseline_clim_ice years 2 onward via analyze_clim_bias.py to
characterize the steady-state bias.

Prerequisites:
    python MiMA_sBM_B_v4.py
    python build_climatology.py ice

Usage:
    python MiMA_sBM_B3_v4.py
    python analyze_clim_bias.py
"""

import os
import numpy as np
import netCDF4 as nc4
from isca import IscaCodeBase, DiagTable, Experiment, Namelist, GFDL_BASE, GFDL_DATA

NCORES   = 32
N_MONTHS = 12*70   # prescribed years (matches baseline overlap) #####

def paths_forcing_suffix(suffix='ice'):
    """Return (forcing_dir, forcing_1yr) for a given suffix.
    """
    tag = '_' + suffix
    forcing_dir  = os.path.join(GFDL_DATA, 'clim_forcing_MiMA_sBM' + tag)
    forcing_1yr  = os.path.join(forcing_dir, 'q_advection_clim_1yr.nc')
    return forcing_dir, forcing_1yr


OZONE_FILE = os.path.join(GFDL_BASE, 'input/rrtm_input_files/ozone_1990.nc')
SST_ICE_FILE   = os.path.join(GFDL_DATA, 'clim_forcing_MiMA_sBM_B_v4/sst_ice_clim_tiled.nc')

FORCING_DIR, FORCING_1YR = paths_forcing_suffix('B_v4') ##### forcing
RESTART_FILE = os.path.join(GFDL_DATA, 'MiMA_sBM_B_v4', 'restarts', 'res0840.tar.gz') ##### restart from A
FORCING_FILE = os.path.join(FORCING_DIR, 'q_advection_clim_tiled.nc')

cb = IscaCodeBase.from_directory(GFDL_BASE)

BASE_NML = Namelist({
    'main_nml': {
        'days'        : 30,
        'hours'       : 0,
        'minutes'     : 0,
        'seconds'     : 0,
        'dt_atmos'    : 600,
        'current_date': [2, 1, 1, 0, 0, 0],
        'calendar'    : 'thirty_day',
    },

    'atmosphere_nml': {
        'idealized_moist_model': True,
    },

    'idealized_moist_phys_nml': {
        'two_stream_gray'    : False,
        'do_rrtm_radiation'  : True,
        'convection_scheme'  : 'SIMPLE_BETTS_MILLER',
        'do_damping'         : True,
        'turb'               : True,
        'mixed_layer_bc'     : True,
        'do_virtual'         : False,
        'do_simple'          : True,
        'roughness_mom'      : 3.21e-05,
        'roughness_heat'     : 3.21e-05,
        'roughness_moist'    : 3.21e-05,
    },

    'spectral_dynamics_nml': {
        'damping_order'            : 4,
        'water_correction_limit'   : 200.e2,
        'reference_sea_level_press': 1.0e5,
        'num_levels'               : 30,
        'valid_range_t'            : [100., 800.],
        'initial_sphum'            : 2.e-6,
        'vert_coord_option'        : 'even_sigma',
        'surf_res'                 : 0.5,
        'scale_heights'            : 11.0,
        'exponent'                 : 7.0,
        'robert_coeff'             : 0.03,
        'do_q_prescribed'          : True,
        'q_prescribed_file'        : 'q_advection_clim_tiled',
        'q_prescribed_field_hori'  : 'dt_q_hori',
        'q_prescribed_field_vert'  : 'dt_q_vert',
    },

    'rrtm_radiation_nml': {
        'solr_cnst'    : 1360,
        'dt_rad'       : 7200,
        'do_read_ozone': True,
        'ozone_file'   : 'ozone_1990',
        'dt_rad_avg'   : 86400,
        'co2ppmv':600, # 2xCO2
    },

    'mixed_layer_nml': {
        'depth'                  : 60,
        'albedo_value'           : 0.22,
        'tconst'                 : 285.,
        'prescribe_initial_dist' : True,
        'evaporation'            : True,
        'do_qflux'               : False,
        'do_explicit'           : True, #
        'do_thermo_ice'         : True, ### Chung: active thermodynamic ice
        'thermo_ice_albedo'     : 0.45, # sea ice albedo, (ocn,ice)=(0.22,0.45)
        'do_var_thermo_ice_albedo':False,
        ### ice nudge
        'do_nudge_ice'             : True, ###
        'do_nudging_correction'    : True, ### 05/25/2026 ###
        'nudge_ice_file_name'      : 'sst_ice_clim_tiled', ###
        'nudge_ice_field'          : 'h_ice', ###
          'time_varying_nudge_ice' : True  , ###
        'do_prescribe_albedo'      : True, ###
        'albedo_file_name'         : 'sst_ice_clim_tiled',
        'albedo_field'             : 'albedo', #
          'time_varying_albedo'    : True
        ### fixed sea ice
    },

    'qe_moist_convection_nml': {
        'rhbm': 0.7,
        'Tmin': 110.,
        'Tmax': 350.,
    },

    'sat_vapor_pres_nml': {
        'do_simple'          : True,
        'tcmin_simple'       : -273,
        'tcmax_simple'       : 500,
        'show_all_bad_values': True,
    },

    'lscale_cond_nml': {
        'do_simple': True,
        'do_evap'  : True,
    },

    'surface_flux_nml': {
        'use_virtual_temp': False,
        'do_simple'       : True,
        'old_dtaudv'      : True,
    },

    'vert_turb_driver_nml': {
        'do_mellor_yamada': False,
        'do_diffusivity'  : True,
        'do_simple'       : True,
        'constant_gust'   : 0.0,
        'use_tau'         : False,
    },

    'diffusivity_nml': {
        'do_entrain': False,
        'do_simple' : True,
    },

    'damping_driver_nml': {
        'do_rayleigh'       : True,
        'trayfric'          : -0.5,
        'sponge_pbottom'    : 50.,
        'do_conserve_energy': True,
    },

    'spectral_init_cond_nml': {
        'initial_temperature': 288,
    },

    'diag_manager_nml': {
        'mix_snapshot_average_fields': False,
    },

    'fms_nml': {
        'domains_stack_size': 600000,
    },

    'fms_io_nml': {
        'threading_write': 'single',
        'fileset_write'  : 'single',
    },
})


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
    print('Tiling climatology: %d years (model years %d-%d) -> %s ...' % (n_years, start_year, start_year + n_years - 1, out_path))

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





def make_diag():
    """Diagnostic table shared by both experiments."""
    diag = DiagTable()

    diag.add_file('atmos_monthly', 30, 'days', time_units='days')
    diag.add_file('atmos_penta'  ,  5, 'days', time_units='days')
    for module, field in [
        ('dynamics',       'ps'),
        ('dynamics',       'ucomp'),
        ('dynamics',       'vcomp'),
        ('dynamics',       'temp'),
        ('dynamics',       'sphum'),
        ('dynamics',       'omega'),
        ('dynamics',       'slp'),
        ('mixed_layer',    't_surf'),
        ('atmosphere',     'precipitation'),
        ('rrtm_radiation', 'olr'),
        ('rrtm_radiation', 'toa_sw'),
    #####
        ('mixed_layer',    'albedo'),
        ('mixed_layer',    'flux_t'),
        ('mixed_layer',    'flux_lhe'),
        ('atmosphere',     'rh'),
        ('rrtm_radiation', 'flux_sw'),
        ('rrtm_radiation', 'flux_lw'),
        ('rrtm_radiation', 'ozone'),
        ('rrtm_radiation', 'co2'),

        ('mixed_layer',    'h_ice'),
        ('mixed_layer',    't_ml'),
        ('mixed_layer',    'flux_ice'),
        ('mixed_layer',    'ice_nudge_flux'),
        ('mixed_layer',    'ice_nudge_correction'),          ### 05/2026
        ('mixed_layer',    'ice_nudge_flux_avg'),            ### 05/2026
        ('mixed_layer',    'ice_nudge_correction_avg'),      ### 05/2026
        ('mixed_layer',    'ice_nudge_flux_thin_avg'),       ### 05/2026
        ('mixed_layer',    'ice_nudge_correction_thin_avg'), ### 05/2026
        ('mixed_layer',    'flux_oceanq'),
        ('rrtm_radiation', 'coszen'),
    ]:
        diag.add_field(module, field, time_avg=True, files=['atmos_monthly','atmos_penta'])

    return diag


exp = Experiment('MiMA_sBM_B3_v4_iceB_ndgcorr', codebase=cb)
exp.inputfiles = [OZONE_FILE, FORCING_FILE, SST_ICE_FILE]
exp.diag_table = make_diag()
exp.namelist   = BASE_NML


if __name__ == '__main__':
    missing = [p for p in [RESTART_FILE, FORCING_1YR] if not os.path.exists(p)]
    if missing:
        print('ERROR: required files missing:')
        for p in missing:
            print('  ' + p)
        if not os.path.exists(RESTART_FILE):
            print('MiMA_sBM_B_v4.py first.')
        if not os.path.exists(FORCING_1YR):
            print('Run build_climatology.py A_v4 first.')
        raise SystemExit(1)

    # Tile climatology with a 1-year buffer on each side so the interpolator
    # always has bracketing records.
    n_years_run = N_MONTHS // 12
#    tile_climatology(FORCING_1YR, FORCING_FILE, n_years=n_years_run + 2, start_year=1)

    cb.compile()

#    run_kwargs = dict(restart_file=RESTART_FILE, use_restart=True, num_cores=NCORES, overwrite_data=True)
    run_kwargs = dict(use_restart=True, num_cores=NCORES, overwrite_data=True)

    done = os.path.exists(os.path.join(GFDL_DATA, 'MiMA_sBM_B3_v4_iceB_ndgcorr', 'run%04d' % N_MONTHS, 'atmos_monthly.nc'))
    if done:
        print('\nMiMA_sBM_B3_v4_iceB_ndgcorr already complete; skipping.')
    else:
        print('\nRunning MiMA_sBM_B3_v4_iceB_ndgcorr (%d months) ...' % N_MONTHS)
        exp.run(829, **run_kwargs)
        for i in range(830, N_MONTHS + 1):
            exp.run(i, num_cores=NCORES, overwrite_data=True)

    print('\nDone. Monthly output:')
    print('  %s/MiMA_sBM_B3_v4_iceB_ndgcorr/run0001-run%04d/atmos_monthly.nc' % (GFDL_DATA, N_MONTHS))
