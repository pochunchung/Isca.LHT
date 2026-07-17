"""
demo_prescribed_lht.py — MiMA run with prescribed moisture advection tendencies.

Reads the dt_q_hori and dt_q_vert tendencies saved by demo_baseline.py and
prescribes them in place of computing moisture advection online.  This isolates
the effect of changing other aspects of the simulation (e.g. CO2, sea surface
temperatures) from changes in moisture transport.

Run demo_baseline.py first.  This script then:

  1. Concatenates the daily-mean forcing files from months 5-7 of the baseline
     into a single file.  Daily-mean records sit at day midpoints, so (unlike
     instantaneous snapshots) no record lands exactly on a month boundary:
     month 5 supplies a record just before t=0 and month 7 one just after the
     end of the prescribed window, so the interpolator can bracket every
     timestep.

  2. Starts from the baseline's month-5 restart (res0005.tar.gz).

  3. Runs 1 month (month 6 of year 2) with prescribed tendencies.

Thermodynamic sea ice is disabled in this configuration.

Usage:
    # Run the baseline first (produces forcing files and restarts):
    python demo_baseline.py
    # Then run the prescribed experiment:
    python demo_prescribed_lht.py
"""

import os
import numpy as np
import netCDF4 as nc4
from isca import IscaCodeBase, DiagTable, Experiment, Namelist, GFDL_BASE, GFDL_DATA

NCORES             = 32
EXP_NAME           = 'demo_prescribed_lht'
PRESCRIBED_MONTHS  = 1      # run month 6 of year 2
BASELINE_START_MONTH = 5    # use the end-of-month-5 restart as the IC
OZONE_FILE = os.path.join(GFDL_BASE, 'input/rrtm_input_files/ozone_1990.nc')

BASELINE_DATA = os.path.join(GFDL_DATA, 'demo_baseline')

# Restart at the end of month 5.  The month-5 daily-mean forcing file supplies a
# record just before t=0 and month 6 one just after, so the interpolator can
# bracket the start of the prescribed run.
RESTART_FILE = os.path.join(BASELINE_DATA, 'restarts', 'res0005.tar.gz')

# Daily-mean forcing files from the baseline (months 5-7): month 5 brackets the
# start (t=0), month 6 covers the prescribed period, month 7 brackets the end.
FORCING_MONTHS = list(range(BASELINE_START_MONTH, BASELINE_START_MONTH + PRESCRIBED_MONTHS + 2))
BASELINE_FORCING_FILES = [
    os.path.join(BASELINE_DATA, 'run%04d' % m, 'q_advection.nc')
    for m in FORCING_MONTHS
]

# Combined forcing file written before the prescribed runs begin.
FORCING_DIR  = os.path.join(GFDL_DATA, 'demo_prescribed_lht_forcing')
FORCING_FILE = os.path.join(FORCING_DIR, 'q_advection.nc')

cb = IscaCodeBase.from_directory(GFDL_BASE)

exp = Experiment(EXP_NAME, codebase=cb)
exp.inputfiles = [OZONE_FILE, FORCING_FILE]

# ── Diagnostics ───────────────────────────────────────────────────────────────
diag = DiagTable()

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

# Monthly-mean moisture advection tendencies — compare against forcing file to
# verify the interpolator is delivering the prescribed values correctly.
diag.add_field('dynamics', 'dt_q_hori', time_avg=True, files=['atmos_monthly'])
diag.add_field('dynamics', 'dt_q_vert', time_avg=True, files=['atmos_monthly'])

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
        'do_q_prescribed'          : True,
        'q_prescribed_file'        : 'q_advection',
        'q_prescribed_field_hori'  : 'dt_q_hori',
        'q_prescribed_field_vert'  : 'dt_q_vert',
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

exp.set_resolution('T42')


def concat_forcing_files(paths, out_path):
    """Concatenate forcing files along the time dimension.

    Uses netCDF4 directly to preserve all variable attributes (units, calendar)
    that xarray silently drops.
    """
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    tmp_path = out_path + '.tmp'
    srcs = [nc4.Dataset(p, 'r') for p in paths]
    try:
        with nc4.Dataset(tmp_path, 'w') as dst:
            dst.setncatts({a: srcs[0].getncattr(a) for a in srcs[0].ncattrs()})
            for name, dim in srcs[0].dimensions.items():
                dst.createDimension(name, None if dim.isunlimited() else len(dim))
            for name, var in srcs[0].variables.items():
                out = dst.createVariable(name, var.datatype, var.dimensions)
                out.setncatts({a: var.getncattr(a) for a in var.ncattrs()})
                if 'time' in var.dimensions:
                    t_ax = var.dimensions.index('time')
                    out[:] = np.concatenate(
                        [src.variables[name][:] for src in srcs], axis=t_ax)
                else:
                    out[:] = var[:]
    finally:
        for src in srcs:
            src.close()
    os.replace(tmp_path, out_path)


if __name__ == '__main__':
    # Check that the baseline has been run
    missing = [p for p in [RESTART_FILE] + BASELINE_FORCING_FILES if not os.path.exists(p)]
    if missing:
        print('ERROR: the following baseline files are missing:')
        for p in missing:
            print('  ' + p)
        print('Run demo_baseline.py first.')
        raise SystemExit(1)

    cb.compile()

    # Build combined forcing file (months 5-7).  Daily-mean records bracket the
    # full prescribed window (month 5 before t=0, month 7 after the end).
    print('Concatenating baseline forcing files (months %d-%d) ...'
          % (FORCING_MONTHS[0], FORCING_MONTHS[-1]))
    concat_forcing_files(BASELINE_FORCING_FILES, FORCING_FILE)
    print('  written to %s' % FORCING_FILE)

    # Run PRESCRIBED_MONTHS monthly runs starting from the month-5 restart.
    print('Running %d prescribed months from %s' % (PRESCRIBED_MONTHS, RESTART_FILE))
    exp.run(1, restart_file=RESTART_FILE, use_restart=True,
            num_cores=NCORES, overwrite_data=True)
    for i in range(2, PRESCRIBED_MONTHS + 1):
        exp.run(i, num_cores=NCORES, overwrite_data=True)

    print()
    print('Prescribed run complete.')
    print('Monthly-mean output:')
    out_dir = os.path.join(GFDL_DATA, EXP_NAME)
    for i in range(1, PRESCRIBED_MONTHS + 1):
        print('  %s/run%04d/atmos_monthly.nc' % (out_dir, i))
