"""
demo_baseline.py — MiMA baseline run that outputs moisture advection tendencies.

Runs MiMA with RRTM radiation, Simple Betts-Miller convection, and a 60 m slab
ocean for 7 months (7 consecutive 30-day runs).  The horizontal and vertical
moisture advection tendencies (dt_q_hori, dt_q_vert) are written as daily means
to a diagnostic file called q_advection.  Those files are the forcing input for
demo_prescribed_lht.py.  Daily means match the production climatological
workflow; the prescribed run then reproduces the daily-mean transport rather
than an instantaneous trajectory.  The 7th month provides a trailing daily
record so the interpolator can bracket the end of the prescribed window (daily
means sit at day midpoints, so there is no record exactly at a month boundary).

Thermodynamic sea ice is disabled in this configuration.

Usage:
    python demo_baseline.py
"""

import os
from isca import IscaCodeBase, DiagTable, Experiment, Namelist, GFDL_BASE, GFDL_DATA

NCORES    = 32
EXP_NAME  = 'demo_baseline'
OZONE_FILE = os.path.join(GFDL_BASE, 'input/rrtm_input_files/ozone_1990.nc')

cb = IscaCodeBase.from_directory(GFDL_BASE)

exp = Experiment(EXP_NAME, codebase=cb)
exp.inputfiles = [OZONE_FILE]

# ── Diagnostics ───────────────────────────────────────────────────────────────
diag = DiagTable()

# Monthly-mean climate fields
diag.add_file('atmos_monthly', 30, 'days', time_units='days')
diag.add_field('dynamics',       'ps',            time_avg=True, files=['atmos_monthly'])
diag.add_field('dynamics',       'ucomp',         time_avg=True, files=['atmos_monthly'])
diag.add_field('dynamics',       'vcomp',         time_avg=True, files=['atmos_monthly'])
diag.add_field('dynamics',       'temp',          time_avg=True, files=['atmos_monthly'])
diag.add_field('dynamics',       'sphum',         time_avg=True, files=['atmos_monthly'])
diag.add_field('dynamics',       'omega',         time_avg=True, files=['atmos_monthly'])
diag.add_field('dynamics',       'slp',           time_avg=True, files=['atmos_monthly'])
diag.add_field('mixed_layer',    't_surf',        time_avg=True, files=['atmos_monthly'])
diag.add_field('atmosphere',     'precipitation', time_avg=True, files=['atmos_monthly'])
diag.add_field('rrtm_radiation', 'olr',           time_avg=True, files=['atmos_monthly'])
diag.add_field('rrtm_radiation', 'toa_sw',        time_avg=True, files=['atmos_monthly'])

# Daily-mean moisture advection tendencies — this file is the forcing for
# demo_prescribed_lht.py.  Daily means (time_avg=True) match the production
# climatological workflow; each daily record is stamped at the day midpoint.
diag.add_file('q_advection', 1, 'days', time_units='days')
diag.add_field('dynamics', 'dt_q_hori', time_avg=True, files=['q_advection'])
diag.add_field('dynamics', 'dt_q_vert', time_avg=True, files=['q_advection'])
diag.add_field('dynamics', 'sphum',     time_avg=True, files=['q_advection'])

exp.diag_table = diag

# ── Namelist ──────────────────────────────────────────────────────────────────
exp.namelist = Namelist({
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
        'do_q_prescribed'          : False,
    },

    'rrtm_radiation_nml': {
        'solr_cnst'    : 1360,
        'dt_rad'       : 7200,
        'do_read_ozone': True,
        'ozone_file'   : 'ozone_1990',
        'dt_rad_avg'   : 86400,
    },

    'mixed_layer_nml': {
        'depth'                  : 60,
        'albedo_value'           : 0.22,
        'tconst'                 : 285.,
        'prescribe_initial_dist' : True,
        'evaporation'            : True,
        'do_qflux'               : False,
        'do_explicit'            : False,
        'do_thermo_ice'          : False,
    },

    'qe_moist_convection_nml': {
        'rhbm': 0.7,
        'Tmin': 110.,
        'Tmax': 350.,
    },

    'sat_vapor_pres_nml': {
        'do_simple'        : True,
        'tcmin_simple'     : -273,
        'tcmax_simple'     : 500,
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
        'do_rayleigh'      : True,
        'trayfric'         : -0.5,
        'sponge_pbottom'   : 50.,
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

exp.set_resolution('T42')

if __name__ == '__main__':
    cb.compile()
    exp.run(1, use_restart=False, num_cores=NCORES, overwrite_data=True)
    for i in range(2, 8):
        exp.run(i, num_cores=NCORES, overwrite_data=True)

    data_dir = os.path.join(GFDL_DATA, EXP_NAME)
    print()
    print('Baseline run complete.')
    print('Moisture advection tendency files:')
    for i in range(1, 8):
        print('  %s/run%04d/q_advection.nc' % (data_dir, i))
    print()
    print('To run the prescribed demo:')
    print('  python demo_prescribed_lht.py')
    print()
    print('demo_prescribed_lht.py will start from the month-5 restart:')
    print('  %s/restarts/res0005.tar.gz' % data_dir)
    print('and prescribe month 6 using the months 5-7 daily-mean tendencies.')
