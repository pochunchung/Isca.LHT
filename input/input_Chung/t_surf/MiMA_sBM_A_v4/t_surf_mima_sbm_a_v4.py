import numpy as np
import xarray as xr
import netCDF4 as nc
from glob import glob


def tile_climatology(clim_path, out_path, n_years, start_year):
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    src = nc4.Dataset(clim_path, 'r')
    base_time = src.variables['time'][:]    # 15, 45, ..., 345 cold start

    # Absolute time for each year: offset by (start_year - 1 + yr) * 360 days
    all_time = np.concatenate([ base_time + (start_year - 1 + yr) * 360  for yr in range(n_years) ])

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

        for field in ('t_surf_mima_sbm_a'):
            data = src.variables[field][:]   # (12, pfull, lat, lon)
            tiled = np.tile(data, (n_years,) + (1,) * (data.ndim - 1))
            dst.variables[field][:] = tiled

    src.close()
    os.replace(tmp, out_path)
    return out_path




Yr=40
##### read in coordinate
file_Mc = '/data/groups/feldl/pochung/Isca_out/MiMA_sBM_A_v4/' #####
lon128 = xr.open_dataset(file_Mc+'run0001/atmos_monthly.nc',decode_times=False)['lon']
lat64  = xr.open_dataset(file_Mc+'run0001/atmos_monthly.nc',decode_times=False)['lat']
lonb   = xr.open_dataset(file_Mc+'run0001/atmos_monthly.nc',decode_times=False)['lonb']
latb   = xr.open_dataset(file_Mc+'run0001/atmos_monthly.nc',decode_times=False)['latb']

t_surf_mima_sbm_a = np.full(( 12*Yr ,len(lat64),len(lon128)),np.nan) # monthly data
for m in range(360,360+12*Yr): # year 31 to 70
  with xr.open_dataset( sorted( glob(file_Mc+'run*/atmos_monthly.nc') )[m] ,decode_times=False) as ds:
    t_surf_mima_sbm_a  [m-360,:,:] =  ds['t_surf'].values # m

###                     mon=12*Yr lat lon
t_surf_mima_sbm_a = t_surf_mima_sbm_a.reshape(Yr,12,len(lat64),len(lon128)).mean(axis=0)


# ==================== 展延參數設定 ====================
n_years = 72      # 70年 + 2年緩衝 = 72年
start_year = 0    # 從 Year 0 開始，讓第一年時間軸變負的，解決 Day 0 cold start 夾擠問題
# ====================================================

###
out_f_name = 't_surf_mima_sbm_a_v4_yr31to70'

out_ds = nc.Dataset(out_f_name,'w',format='NETCDF4')
out_ds.createDimension('time', None) ###
out_ds.createDimension('lat', len(lat64))
out_ds.createDimension('lon', len(lon128))
out_ds.createDimension('latb', len(latb))
out_ds.createDimension('lonb', len(lonb))
time  = out_ds.createVariable('time', 'f4', ('time',)) ###
latt  = out_ds.createVariable('lat', 'f4', ('lat',))
lonn  = out_ds.createVariable('lon', 'f4', ('lon',))
latbb = out_ds.createVariable('latb', 'f4', ('latb',))
lonbb = out_ds.createVariable('lonb', 'f4', ('lonb',))

time[:] = np.arange(15, 360, 30)
time.units = "days since 0000-01-01 00:00:00.0"
time.calendar = "THIRTY_DAY_MONTHS"
time.long_name = "time"
time.cartesian_axis = "T"

latt[:] = lat64
latt.long_name = "latitude"
latt.units = "degrees_north"
latt.cartesian_axis = "Y"

lonn[:] = lon128
lonn.long_name = "longitude"
lonn.units = "degrees_east"
lonn.cartesian_axis = "X"

latbb[:] = latb
latbb.long_name = "latitude edges"
latbb.units = "degrees_north"
latbb.cartesian_axis = "Y"

lonbb[:] = lonb
lonbb.long_name = "longitude edges"
lonbb.units = "degrees_east"
lonbb.cartesian_axis = "X"

# t_surf_mima_sbm_a
var_name = "t_surf_mima_sbm_a"
out_h = out_ds.createVariable( var_name, 'f4', ('time', 'lat', 'lon') )
out_h.long_name = "surface temperature"
out_h.units = 'K'
out_h[:] = t_surf_mima_sbm_a

out_ds.close()





