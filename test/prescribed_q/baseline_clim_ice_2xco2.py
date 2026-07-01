"""
baseline_clim_ice_2xco2.py — 5-year free MiMA baseline with sea ice and 2xCO2.

Identical to baseline_clim_ice.py except:
  - experiment name: 'baseline_clim_ice_2xco2'
  - co2ppmv = 600 in rrtm_radiation_nml (2× the RRTM default of 300 ppm)

Used for the symmetry test of the climatological prescribed-Q methodology:
compare bias pattern in clim_prescribed_ice (1xCO2) vs clim_prescribed_ice_2xco2
(2xCO2). If bias patterns are similar, the diagnosed climate response cancels
the bias.

Saves the same outputs:
  - Monthly-mean state variables (atmos_monthly.nc) for climate analysis
  - Daily-mean moisture advection tendencies (q_advection_daily.nc) for
    building a climatological forcing file

Prerequisites:
    none

Usage:
    python baseline_clim_ice_2xco2.py
    python build_climatology.py ice_2xco2
    python test_clim_prescribed_ice_2xco2.py
"""

import os
from isca import IscaCodeBase, DiagTable, Experiment, Namelist, GFDL_BASE, GFDL_DATA

NCORES   = 32
N_MONTHS = 480   # 40 years

THIS_DIR   = os.path.dirname(os.path.abspath(__file__))
OZONE_FILE = os.path.join(GFDL_BASE, 'input/rrtm_input_files/ozone_1990.nc')

cb = IscaCodeBase.from_directory(GFDL_BASE)

exp = Experiment('baseline_clim_ice_2xco2', codebase=cb)
exp.inputfiles = [OZONE_FILE]

diag = DiagTable()

diag.add_file('atmos_monthly', 30, 'days', time_units='days')
for module, field in [
    ('dynamics',       'ps'),
    ('dynamics',       'ucomp'),
    ('dynamics',       'vcomp'),
    ('dynamics',       'temp'),
    ('dynamics',       'sphum'),
    ('dynamics',       'omega'),
    ('mixed_layer',    't_surf'),
    ('mixed_layer',    'ice_conc'),     # sea-ice concentration
    ('mixed_layer',    'h_ice'),        # sea-ice thickness (internal var h_thermo_ice)
    ('mixed_layer',    'flux_ice'),     # conductive heat flux through ice (internal var flux_thermo_ice)
    ('mixed_layer',    'albedo'),       # surface albedo
    ('mixed_layer',    't_ml'),         # mixed-layer (ocean) temperature
    ('atmosphere',     'precipitation'),
    ('rrtm_radiation', 'olr'),
    ('rrtm_radiation', 'toa_sw'),
]:
    diag.add_field(module, field, time_avg=True, files=['atmos_monthly'])

# Daily-mean tendencies for climatology construction
diag.add_file('q_advection_daily', 1, 'days', time_units='days')
diag.add_field('dynamics', 'dt_q_hori', time_avg=True, files=['q_advection_daily'])
diag.add_field('dynamics', 'dt_q_vert', time_avg=True, files=['q_advection_daily'])

exp.diag_table = diag
exp.namelist = Namelist({
    'main_nml': {
        'days'        : 30,
        'hours'       : 0,
        'minutes'     : 0,
        'seconds'     : 0,
        'dt_atmos'    : 600,
        'current_date': [1, 1, 1, 0, 0, 0],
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
        'co2ppmv'      : 600,            # 2× RRTM default (300 ppm)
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

if __name__ == '__main__':
    cb.compile()

    exp.run(1, use_restart=False, num_cores=NCORES)
    for i in range(2, N_MONTHS + 1):
        exp.run(i, num_cores=NCORES)

    print('\nDone. Output in %s/baseline_clim_ice_2xco2/' % GFDL_DATA)
    print('  Year-1 restart: %s/baseline_clim_ice_2xco2/restarts/res0012.tar.gz' % GFDL_DATA)
    print('  Daily tendencies: run0001-run%04d/q_advection_daily.nc' % N_MONTHS)
    print('\nNext step: python build_climatology.py ice_2xco2')
