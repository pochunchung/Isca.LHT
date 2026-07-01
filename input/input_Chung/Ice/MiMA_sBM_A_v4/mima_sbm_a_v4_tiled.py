import numpy as np
import xarray as xr
import netCDF4 as nc
from glob import glob
Yr=40
##### read in coordinate
file_Mc = '/data/groups/feldl/pochung/Isca_out/MiMA_sBM_A_v4/' #####
lon128 = xr.open_dataset(file_Mc+'run0001/atmos_monthly.nc',decode_times=False)['lon']
lat64  = xr.open_dataset(file_Mc+'run0001/atmos_monthly.nc',decode_times=False)['lat']
lonb   = xr.open_dataset(file_Mc+'run0001/atmos_monthly.nc',decode_times=False)['lonb']
latb   = xr.open_dataset(file_Mc+'run0001/atmos_monthly.nc',decode_times=False)['latb']

h_ice  = np.full(( 12*Yr ,len(lat64),len(lon128)),np.nan) # monthly data
albedo = np.full(( 12*Yr ,len(lat64),len(lon128)),np.nan)
for m in range(360,360+12*Yr): # year 31 to 70
  with xr.open_dataset( sorted( glob(file_Mc+'run*/atmos_monthly.nc') )[m] ,decode_times=False) as ds:
    h_ice  [m-360,:,:] =  ds['h_ice'].values # m
    albedo [m-360,:,:] =  ds['albedo'].values

###                     mon=12*Yr lat lon
h_ice  = h_ice.reshape(Yr,12,len(lat64),len(lon128)).mean(axis=0)
albedo = albedo.reshape(Yr,12,len(lat64),len(lon128)).mean(axis=0)

# ==================== 展延參數設定 ====================
n_years = 72
start_year = 1
# ====================================================
###
out_f_name = 'mima_sbm_a_v4_yr31to70_tiled.nc'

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

base_time = np.arange(15, 360, 30)  # [15, 45, ..., 345]
all_time = np.concatenate([ base_time + (start_year - 1 + yr) * 360 for yr in range(n_years) ])
time[:] = all_time

time.units = "days since 0001-01-01 00:00:00.0"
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

var_name = "h_ice"
out_h = out_ds.createVariable(var_name, 'f4', ('time', 'lat', 'lon'))
out_h.long_name = "sea ice thickness"
out_h.units = 'm'
# --- 修改資料寫入：使用 np.tile 將 12 個月的平均資料複製平鋪 n 次 ---
h_ice_tiled = np.tile(h_ice, (n_years, 1, 1))
out_h[:] = h_ice_tiled

var_name = "albedo"
out_h = out_ds.createVariable(var_name, 'f4', ('time', 'lat', 'lon'))
out_h.long_name = "albedo"
out_h.units = 'none'
# --- 修改資料寫入：使用 np.tile 將 12 個月的平均資料複製平鋪 n 次 ---
albedo_tiled = np.tile(albedo, (n_years, 1, 1))
out_h[:] = albedo_tiled

out_ds.close()

