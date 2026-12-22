''' 
original code from Arnaud Laurent (Laurent et al., 2026)
to create a forcing file for alkalinity addition

Then modified for LiveOcean OAE experiment
'''
from datetime import datetime
import numpy as np
import xarray as xr
import sys
from lo_tools import Lfun, zfun, zrfun
from lo_tools import plotting_functions as pfun

Ldir = Lfun.Lstart()

# set output location
out_dir = ('../../../LO_output/forcing/cas7/alkalinity_dosing/')
Lfun.make_dir(out_dir)

##################################################################
# determine location of 15x15 alkalinty addition patch

# Location of grid file and output file
# Get grid data
G = zrfun.get_basic_info(Ldir['data'] / 'grids/cas7/grid.nc', only_G=True)
grid_ds = xr.open_dataset(Ldir['data'] / 'grids/cas7/grid.nc')
mask_rho = grid_ds.mask_rho.values
lon = grid_ds.lon_rho.values
lat = grid_ds.lat_rho.values
lon_u = grid_ds.lon_u.values
lat_u = grid_ds.lat_u.values
lon_v = grid_ds.lon_v.values
lat_v = grid_ds.lat_v.values
plon, plat = pfun.get_plon_plat(lon,lat)
lons = lon[0,:]
lats = lat[:,0]

# offshore location closer to model boundaries
site_lon_test = -127.25
site_lat_test = 45.5
# get nearest lat/lon indices to random point selected on google maps
site_y = min(range(len(lats)), key=lambda i: abs(lats[i]-site_lat_test))
site_x = min(range(len(lons)), key=lambda i: abs(lons[i]-site_lon_test))
# get actual lat/lon
site_lon = lons[site_x]
site_lat = lats[site_y]

# error checking
if (site_lon < lons[0]) or (site_lon > lons[-1]):
    print('ERROR: lon out of bounds')
    sys.exit()
if (site_lat < lats[0]) or (site_lat > lats[-1]):
    print('ERROR: lat out of bounds')
    sys.exit()
# find central cell location
ix = zfun.find_nearest_ind(lons, site_lon)
iy = zfun.find_nearest_ind(lats, site_lat)
# error checking (make sure we aren't on land)
if mask_rho[iy,ix] == 0:
    print('ERROR: point on land mask. Exiting.')
    sys.exit()

##################################################################
# add alkalinity to the patch at the surface only

# Get the eta and xi values for the patch
pad = 7 # (15-1)/2
xi_min = ix-pad
xi_max = ix+pad+1
eta_min = iy-pad
eta_max = iy+pad+1

# Alkalinity addition rate (mol s-1)
# just add something for testing for now
addrate = 1

# vertical location for dosing
# note: surface in LO is k-30
# for now, just adding to surface layer, so kmin and kmax are the same
kmin = 30
kmax = 30

# Set dosing dates. In this case, just for one day
addition_time = [datetime(2020,5,31),datetime(2020,5,31)]

##################################################################
# Create empty netCDF forcing file

template_time = np.arange(np.datetime64("2020-05-01"),
                          np.datetime64("2020-08-01"),
                          np.timedelta64(1, "D")).astype("datetime64[ns]")

# get size of LO grid
neta, nxi = grid_ds.mask_rho.shape
# create template zero field
zero_field = np.zeros((template_time.size, neta, nxi), dtype=np.float64)

# initialize empty dataset
ds = xr.Dataset(
    data_vars={
        # alkalinity addition rate
        'add_dTA': (('add_time', 'eta_rho', 'xi_rho'),
                    zero_field.copy(),
                    {'units': 'mol s-1',
                    'long_name': 'dTA addition rate',
                    'coordinates': 'lat_rho lon_rho',},),

        # deepest s-level for alkalinity addition
        'add_kmin': (('add_time', 'eta_rho', 'xi_rho'),
                    zero_field.copy(),
                    {'units': 'nondimensional',
                     'long_name': 'minimum s-level for addition',
                     'standard_name': 'minimum s-level',
                     'coordinates': 'lat_rho lon_rho',},),

        # shallowest s-level for alkalinity addition
        'add_kmax': (('add_time', 'eta_rho', 'xi_rho'),
                    zero_field.copy(),
                    {'units': 'nondimensional',
                    'long_name': 'maximum s-level for addition',
                    'standard_name': 'maximum s-level',
                    'coordinates': 'lat_rho lon_rho',},),},

    # add dataset coordinate data
    coords={'add_time': ('add_time', template_time),
            'eta_rho': np.arange(neta),
            'xi_rho': np.arange(nxi),
            'lon_rho': (('eta_rho', 'xi_rho'),grid_ds.lon_rho.values,
                         {'units': 'degree_east',
                        'long_name': 'longitude of RHO-points',
                        'standard_name': 'longitude',},),
            'lat_rho': (('eta_rho', 'xi_rho'),grid_ds.lat_rho.values,
                        {'units': 'degree_north',
                        'long_name': 'latitude of RHO-points',
                        'standard_name': 'latitude',},),},

    # add ds description
    attrs={'description': 'Alkalinity addition forcing file for ROMS_OAE'},)

# add more metadata for time variable
ds['add_time'].attrs['long_name'] = 'time since initialization'

##################################################################
# Fill in netCDF forcing file with alkalinity addition data

# get the times to add alkalinity
addition_time_mask = ((template_time >= np.datetime64(addition_time[0], 'D')) &
                      (template_time <= np.datetime64(addition_time[1], 'D')))

# apply alkalinity dosing amount over specified period and vertical s-levels
ds.add_dTA.values[addition_time_mask,eta_min:eta_max,xi_min:xi_max] += addrate
# keep vertical levels the same for all time, so they don't interpolate funny
ds.add_kmin.values[:,eta_min:eta_max,xi_min:xi_max] += kmin
ds.add_kmax.values[:,eta_min:eta_max,xi_min:xi_max] += kmax

##################################################################
# Save forcing file

print('Saving')
ds.to_netcdf(str(out_dir) + 'TEST_alk_addition_file.nc')

print('Done')


