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

h_ice_MiMA_sBM_A  = np.full(( 12*Yr ,len(lat64),len(lon128)),np.nan) # monthly data
albedo_MiMA_sBM_A = np.full(( 12*Yr ,len(lat64),len(lon128)),np.nan)
for m in range(360,360+12*Yr): # year 31 to 70
  with xr.open_dataset( sorted( glob(file_Mc+'run*/atmos_monthly.nc') )[m] ,decode_times=False) as ds:
    h_ice_MiMA_sBM_A  [m-360,:,:] =  ds['h_ice'].values # m
    albedo_MiMA_sBM_A [m-360,:,:] =  ds['albedo'].values

###                     mon=12*Yr lat lon
h_ice_MiMA_sBM_A  = h_ice_MiMA_sBM_A.reshape(Yr,12,len(lat64),len(lon128)).mean(axis=0)
albedo_MiMA_sBM_A = albedo_MiMA_sBM_A.reshape(Yr,12,len(lat64),len(lon128)).mean(axis=0)
###
out_f_name = 'mima_sbm_a_v4_yr31to70.nc'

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

# h_ice_MiMA_sBM_A
var_name = "h_ice_mima_sbm_a"
out_h = out_ds.createVariable( var_name, 'f4', ('time', 'lat', 'lon') )
out_h.long_name = "sea ice thickness"
out_h.units = 'm'
out_h[:] = h_ice_MiMA_sBM_A
# albedo_MiMA_sBM_A
var_name = "albedo_mima_sbm_a"
out_a = out_ds.createVariable( var_name, 'f4', ('time', 'lat', 'lon') )
out_a.long_name = "albedo"
out_a.units = 'none'
out_a[:] = albedo_MiMA_sBM_A

out_ds.close()

