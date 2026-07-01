"""
baseline_clim_ice.py — 5-year free-running MiMA baseline with thermodynamic
sea ice, for use as the basis of an ice-on prescribed-Q symmetry test.

Identical to baseline_clim.py except:
  - experiment name: 'baseline_clim_ice'
  - do_thermo_ice = .true. in mixed_layer_nml

Saves the same outputs:
  - Monthly-mean state variables (atmos_monthly.nc) for climate analysis
  - Daily-mean moisture advection tendencies (q_advection_daily.nc) for
    building a climatological forcing file

The year-1 restart (res0012.tar.gz) is the branch point for prescribed runs.
Years 2-5 daily tendencies are averaged into the climatology (year 1 is
discarded as spin-up).

Prerequisites:
    none

Usage:
    python MiMA_sBM_A_v4.py
    python build_climatology.py A_v4           # builds from baseline_clim_ice
"""

import os
from isca import IscaCodeBase, DiagTable, Experiment, Namelist, GFDL_BASE, GFDL_DATA

NCORES   = 32
#N_MONTHS = 12*70   # 12*years

THIS_DIR     = os.path.dirname(os.path.abspath(__file__))
OZONE_FILE   = os.path.join(GFDL_BASE, 'input/rrtm_input_files/ozone_1990.nc')
SST_ICE_FILE = os.path.join(GFDL_DATA, 'clim_forcing_MiMA_sBM_B_v4/sst_ice_clim_tiled.nc')
FORCING_FILE = os.path.join(GFDL_DATA, 'clim_forcing_MiMA_sBM_B_v4/q_advection_clim_tiled.nc')


RESTART_FILE = os.path.join(GFDL_DATA, 'MiMA_sBM_B_v4', 'restarts', 'res0840.tar.gz') ##### restart from B

cb = IscaCodeBase.from_directory(GFDL_BASE)

exp = Experiment('MiMA_sBM_B_LHT2_fixedSST_v4', codebase=cb)
exp.inputfiles = [OZONE_FILE, SST_ICE_FILE, FORCING_FILE]

diag = DiagTable()

diag.add_file('atmos_monthly', 30, 'days', time_units='days')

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
    diag.add_field(module, field, time_avg=True, files=['atmos_monthly'])

## Daily-mean tendencies for climatology construction (time_avg=True → daily mean)
#diag.add_file('q_advection_daily', 1, 'days', time_units='days')
#diag.add_field('dynamics', 'dt_q_hori', time_avg=True, files=['q_advection_daily'])
#diag.add_field('dynamics', 'dt_q_vert', time_avg=True, files=['q_advection_daily'])

exp.diag_table = diag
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
        'do_thermo_ice'         : False, ### Chung: active thermodynamic ice ##### !!!
        'thermo_ice_albedo'     : 0.45, # sea ice albedo, (ocn,ice)=(0.22,0.45)
        'do_var_thermo_ice_albedo':False,
        ### ice nudge
        'do_nudge_ice'             : True, ###
        'nudge_ice_file_name'      : 'sst_ice_clim_tiled', ###
        'nudge_ice_field'          : 'h_ice', ###
          'time_varying_nudge_ice' : True  , ###
        'do_prescribe_albedo'      : False, ###
        'albedo_file_name'         : 'sst_ice_clim_tiled',
        'albedo_field'             : 'albedo', #
          'time_varying_albedo'    : True,
        ### fixed sea ice
        'do_sc_sst'                : True,
         'sst_file'                : 'sst_ice_clim_tiled',
         'sst_field'               : 't_surf'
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

    exp.run(828, use_restart=True, num_cores=NCORES, overwrite_data=True )
#    exp.run(1, use_restart=True, num_cores=NCORES, overwrite_data=True , restart_file=RESTART_FILE)
    for i in range(829, 840+1):
        exp.run(i, num_cores=NCORES, overwrite_data=True)

