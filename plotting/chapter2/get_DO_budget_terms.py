# Modified Jilian's budget code to get DO rate terms
# in different sub-basins of Puget Sound
# for loading and no-loading runs

# O2 production from new (NO3) and regenrated production(NH4)
# O2 consumption in water column (nitrification + remi) + sediment (denitrification)

# Original file from Jilian: https://github.com/Jilian0717/LO_user/blob/main/tracer_budget/two_layer/get_DO_bgc_air_sea_shallow_deep.py
# modified by me

import xarray as xr
import numpy as np
import matplotlib.pyplot as plt
from lo_tools import zfun, zrfun, Lfun
from datetime import datetime, timedelta
import scipy
import pickle, sys
import pandas as pd
from time import time
tt0 = time()

#-----------------------------------------------

burial=50 # 50% burial of sinking detritus in the Salish Sea

# gtagex = 'cas7_t1_x11b' # loading
gtagex = 'cas7_t1noDIN_x11b' # no-loading

print(gtagex)

basins = ['hoodcanal','whidbey','mainbasin','southsound']
basin_seg_dict = {'hoodcanal':'hc_m',
                  'whidbey':'wb_p',
                  'mainbasin':'hc_p',
                  'southsound':'ss_m'}

#%------------------------------------------------
Ldir = Lfun.Lstart()
# Ldir['roms_out'] = Ldir['roms_out2']
# Ldir['roms_out'] = Ldir['roms_out1']
# Ldir['roms_out'] = Ldir['roms_out5'] 
Ldir['roms_out'] = Ldir['roms_out'] # testing on local pc or no-loading run
Ldir['gtagex'] = gtagex

# ds0 = '2017.01.01'
# ds1 = '2017.01.02'
year = '2017'

# jan
# done
# ds0 = '2017.01.01'
# ds1 = '2017.01.31'
# feb
# done
# ds0 = '2017.02.01'
# ds1 = '2017.02.28'
# mar
# done
# ds0 = '2017.03.01'
# ds1 = '2017.03.31'
# apr
# done
# ds0 = '2017.04.01'
# ds1 = '2017.04.30'
# may
# done
# ds0 = '2017.05.01'
# ds1 = '2017.05.31'
# jun
# done
# ds0 = '2017.06.01'
# ds1 = '2017.06.30'

# jul
# done
# ds0 = '2017.07.01'
# ds1 = '2017.07.31'
# aug
# done
# ds0 = '2017.08.01'
# ds1 = '2017.08.31'
# sep
# done
# ds0 = '2017.09.01'
# ds1 = '2017.09.30'
# oct
# done
# ds0 = '2017.10.01'
# ds1 = '2017.10.31'
# nov
# done
# ds0 = '2017.11.01'
# ds1 = '2017.11.30'
# dec
# running
ds0 = '2017.12.01'
ds1 = '2017.12.31'

# where to put output figures
out_dir = Ldir['LOo'] / 'chapter_2' / 'data' / ('DO_budget_terms_'+year+'.01.01_'+year+'.12.31')
Lfun.make_dir(out_dir)


Ldir['ds0'] = ds0
in_dir = Ldir['roms_out'] / Ldir['gtagex']
G, S, T = zrfun.get_basic_info(in_dir / ('f' + Ldir['ds0']) / 'ocean_his_0002.nc')

fn0 = xr.open_dataset(in_dir / ('f' + Ldir['ds0']) / 'ocean_his_0002.nc')
# # original code to get grid cell size
# dx = 1/fn0.pm.values
# dy = 1/fn0.pn.values
# lonr = fn0.lon_rho.values
# latr = fn0.lat_rho.values
# area = dx * dy
# NX, NY = dx.shape

# Get Puget Sound mask to make the code goes faster
basin_mask_ds = xr.open_dataset('../../../LO_output/chapter_2/data/basin_masks_from_pugetsoundDObox.nc')
mask_ps = basin_mask_ds.mask_pugetsound.values

######################################################
# AI assisted code to crop grid to just Puget Sound, so the code runs faster

# Puget sound mask lat/lon/depth
mask_lon = basin_mask_ds['lon_rho'].values
mask_lat = basin_mask_ds['lat_rho'].values
mask_h = basin_mask_ds['h'].values

# full model domain lat/lon/depth
model_lon = fn0['lon_rho'].values
model_lat = fn0['lat_rho'].values
model_h = fn0['h'].values

# get bottom left corner lat/lon for the mask
target_lon = mask_lon[0, 0]
target_lat = mask_lat[0, 0]

# get squared distance between the mask's bottom left corner and every point in the model domain
distance2 = ((model_lon - target_lon) ** 2
    + (model_lat - target_lat) ** 2)

# get the coordinate of the closest point in the model domain to the mask's bottom left corner
eta0, xi0 = np.unravel_index(np.nanargmin(distance2),model_lon.shape)

# get model domain index corresponding to the mask's upper right corner
eta1 = eta0 + mask_lon.shape[0]
xi1 = xi0 + mask_lon.shape[1]

# code to get cropped grid cell size
# Crop static grid variables to the extracted Puget Sound box.
dx = 1 / fn0.pm.values[eta0:eta1, xi0:xi1]
dy = 1 / fn0.pn.values[eta0:eta1, xi0:xi1]
lonr = fn0.lon_rho.values[eta0:eta1, xi0:xi1]
latr = fn0.lat_rho.values[eta0:eta1, xi0:xi1]
area = dx * dy
NX, NY = area.shape
# Read the mask on the same cropped grid.
mask_ps = basin_mask_ds.mask_pugetsound.values
mask_ps_bool = mask_ps == 1
# Confirm alignment.
assert area.shape == mask_ps_bool.shape
assert (NX, NY) == (441, 177)

######################################################


AttSW = np.zeros((NX, NY)) + 0.05
AttSW[(lonr > -123.89) & (latr < 50.29) & (latr > 47.02)] = 0.15
AttSW[(lonr > -125.31) & (lonr < -123.89) & (latr < 51.02) & (latr > 49.13)] = 0.15

dt0 = datetime.strptime(ds0, Lfun.ds_fmt)
dt1 = datetime.strptime(ds1, Lfun.ds_fmt)
dt00 = dt0

#% air-sea flux related parameters
dtdays = 3600 * (1.0/86400) / 1
cff2_air = dtdays * 0.31 * 24 / 100
# formulation for Schmidt number coefficient
A_O2 = 1953.4; B_O2 = 128.0; C_O2 = 3.9918
D_O2 = 0.050091; E_O2 = 0.0
# Calculate O2 saturation concentration using Garcia and Gordon
#  L and O (1992) formula, (EXP(AA) is in ml/l).
OA0 = 2.00907       # Oxygen saturation coefficients
OA1 = 3.22014;      OA2 = 4.05010;       OA3 = 4.94457
OA4 = -0.256847;    OA5 = 3.88767;       OB0 = -0.00624523
OB1 = -0.00737614;  OB2 = -0.0103410;    OB3 = -0.00817083
OC0 = -0.000000488682    


# create dictionary of empty dataframes
df_dict = {'hoodcanal': pd.DataFrame(),
           'whidbey': pd.DataFrame(),
           'mainbasin': pd.DataFrame(),
           'southsound': pd.DataFrame()}

cnt = 0

# get basin indices
basin_indices = {}
# get segment information
seg_name = Ldir['LOo'] / 'extract' / 'tef2' / 'seg_info_dict_cas7_cps_trapsN00.p'
seg_df = pd.read_pickle(seg_name)
# get segment name
for basin in basins:
    segment = basin_seg_dict[basin]
    ji_list = seg_df[segment]['ji_list']
    jj_full = np.asarray([x[0] for x in ji_list])
    ii_full = np.asarray([x[1] for x in ji_list])
    # convert basin indices to indices that match the Puget Sound mask
    jj = jj_full - eta0
    ii = ii_full - xi0
    # add basin indices to dict
    basin_indices[basin] = (jj, ii)
    # verify that the basin indices are within the cropped Puget Sound box
    if (np.any(jj < 0) or np.any(jj >= NX)or np.any(ii < 0) or np.any(ii >= NY)):
        raise IndexError(f'{basin} contains indices outside the cropped Puget Sound box')

############################################################
# Loop through each history file
while dt00 <= dt1:  # loop each day and every history file
    print(dt00)
    sys.stdout.flush()
    ds00 = dt00.strftime(Lfun.ds_fmt)
    fn_list = Lfun.get_fn_list('hourly', Ldir, ds00, ds00)
    
    for hr,fn in enumerate(fn_list[0:-1]): 
        print('    hour {}'.format(hr+1))
        sys.stdout.flush()
        # print(fn)

        ds = xr.open_dataset(fn)

        # crop to just Puget Sound to speed things up
        ds_crop = ds.isel(eta_rho=slice(eta0, eta1),xi_rho=slice(xi0, xi1))

        swrad = ds_crop.swrad.values.squeeze()
        chl = ds_crop.chlorophyll.values.squeeze()
        zeta = ds_crop.zeta.values.squeeze()
        h = ds_crop.h.values
        z_w = zrfun.get_z(h, zeta, S, only_w=True)
        zrho = zrfun.get_z(h, zeta, S, only_rho=True)
        dz = np.diff(z_w, axis=0)
        salt = ds_crop.salt.values.squeeze()
        NH4 = ds_crop.NH4.values.squeeze()
        NO3 = ds_crop.NO3.values.squeeze()
        phy = ds_crop.phytoplankton.values.squeeze()
        SDeN = ds_crop.SdetritusN.values.squeeze()
        LDeN = ds_crop.LdetritusN.values.squeeze()
        Oxy = ds_crop.oxygen.values.squeeze()

       # PARsur = PARfrac * swrad #* rho0 * Cp # surface PAR, watts/m2
        Att = np.zeros(salt.shape)
        #ExpAtt = np.zeros(Att.shape)
        nk,ni,nj = Att.shape
        PAR = np.zeros([nk+1, ni, nj])
        #PAR[-1,:,:] = PARsur  
        PAR[-1,:,:] = 0.43 * swrad  
#
        Oxy_pro = np.zeros(Att.shape) # O2 production
        Oxy_nitri = np.zeros(Att.shape) # O2 consumption by nitrification in water column
        Oxy_remi = np.zeros(Att.shape) # O2 consumption by remineralization in water column
        Oxy_sed = np.zeros([ni,nj]) # O2 consumption by SOD
        
        vol = np.diff(z_w,axis=0) * area # grid cell volume
        
        #if np.nanmin(PARsur) > 0: # doing photosysnthesis
        if np.nanmin(0.43*swrad) > 0: # doing photosysnthesis
            for k in np.arange(29,-1,-1): # surface to bottom, i.e. water column                
                # O2 production from photosynthesis, mmol O2/m3/hr ??????????????
                Att[k,:,:] = (AttSW + 0.012*chl[k,:,:] - 0.0065*(salt[k,:,:]-32))* (z_w[k+1,:,:] - z_w[k,:,:])                       
                PAR[k,:,:] = PAR[k+1,:,:] * (1-np.exp(-Att[k,:,:]))/Att[k,:,:] # average at cell center
                fac1 = PAR[k,:,:] * 0.07 
                Epp = 1.7/np.sqrt(1.7*1.7 + fac1*fac1)
                t_PPmax = Epp*fac1
                cff1 = NH4[k,:,:] * 10; cff1[cff1<0] = 0
                cff2 = NO3[k,:,:] * 10; cff2[cff2<0] = 0

                inhNH4 = 1.0/(1.0+cff1)


                cff4 = dtdays * t_PPmax * 10 * inhNH4/(1.0 + cff2 + 2.0*np.sqrt(cff2)) * phy[k,:,:]
                cff5 = dtdays * t_PPmax * 10 / (1.0 + cff1 + 2.0 * np.sqrt(cff1)) * phy[k,:,:]
                       
                #Oxy_pro[k,:,:] = N_Flux_NewProd*rOxNO3 + N_Flux_RegProd*rOxNH4
                Oxy_pro[k,:,:] = NO3[k,:,:] * cff4 * 138/16 + NH4[k,:,:] * cff5 * 106/16 

                # O2 comsumption by nitrification in water column, mmol O2/m3/hr ??????????????            
                fac2 = Oxy[k,:,:]
                fac2[fac2<0] = 0
                fac3 = fac2/(3+fac2)
                fac3[fac3<0] = 0
                Oxy_nitri[k,:,:] = 2.0 * NH4[k,:,:] * dtdays * 0.05 * fac3
              
                PAR[k,:,:] = PAR[k+1,:,:] * np.exp(-Att[k,:,:])  # !!! light attenuation at the bottom of grid cell !!!!
            
        else: # PARsur = 0, nitrification occurs at the maximum rate (NitriR)
            for k in np.arange(29,-1,-1):
                Oxy_nitri[k,:,:] = 2.0 * NH4[k,:,:] * dtdays * 0.05
            
        
        #O2 consumption by remineralization in water column, mmol O2/m3/hr ??????????????
        for k in np.arange(0,30):
            Oxy_remi[k,:,:] = (SDeN[k,:,:]*dtdays*0.1*1 + LDeN[k,:,:]*dtdays*0.1*1) * 106/16

        # mmol O2/m3/hr to mmol O2/hr
        Oxy_pro = Oxy_pro * vol 
        Oxy_nitri = Oxy_nitri * vol # 
        Oxy_remi = Oxy_remi * vol #   

        #---------- sediment SOD: a more strict way ----------
        # LdetritusN decomposition in sediment
        cff1_L = (LDeN[0,:,:] *(1-burial/100) * 80)/24 / dz[0,:,:] * 1  # mmol/m2/hr --> mmol/m3     
        NH4_gain_L = np.zeros([NX,NY])        
        for i in range(NX): # loop the whole domain
            for j in range(NY):
                if cff1_L[i,j]*106/16 <= Oxy[0,:,:][i,j]:  # use O2: PN + O2 --> NH4; Oxy[0,:,:] is bottom oxygen                                        
                    NH4_gain_L[i,j] = cff1_L[i,j] #mmol/m3, NH4 gain from decomposing LdetN                                                                             
        NH4_gain_flux_L = NH4_gain_L * area * dz[0,:,:] # mmol but the actual unit is mmol/hr
        # SdetritusN decomposition in sediment
        cff1_S = (SDeN[0,:,:] *(1-burial/100) * 8)/24 / dz[0,:,:] * 1  # mmol/m2/hr --> mmol/m3     
        NH4_gain_S = np.zeros([NX,NY])        
        for i in range(NX): # loop the whole domain
            for j in range(NY):
                if cff1_S[i,j]*106/16 <= Oxy[0,:,:][i,j]:  # use O2: PN + O2 --> NH4; Oxy[0,:,:] is bottom oxygen                                        
                    NH4_gain_S[i,j] = cff1_S[i,j] #mmol/m3, NH4 gain from decomposing LdetN                                                                             
        NH4_gain_flux_S = NH4_gain_S * area * dz[0,:,:] # mmol but the actual unit is mmol/hr
        
        NH4_gain_flux = NH4_gain_flux_L + NH4_gain_flux_S
                
        #---------- air-sea flux ----------
        Uwind = ds_crop.Uwind.values.squeeze()
        Vwind = ds_crop.Vwind.values.squeeze()
        temp_surf = ds_crop.temp.values[0,-1,:,:] # surface temp
        salt_surf = ds_crop.salt.values[0,-1,:,:] # surface salt
        Oxy_surf = ds_crop.oxygen.values[0,-1,:,:] # surface O2
        # Compute O2 transfer velocity: u10squared (u10 in m/s)
        u10squ = Uwind * Uwind + Vwind * Vwind  # ifdef BULK_FLUXES
        
        SchmidtN_Ox = A_O2 - temp_surf*(B_O2 - temp_surf*(C_O2 - temp_surf*(D_O2 - temp_surf*E_O2)))

        cff3 = cff2_air * u10squ * np.sqrt(660.0/SchmidtN_Ox)  # m
        TS = np.log((298.15-temp_surf)/(273.15+temp_surf))
        AA = OA0 + TS*(OA1+TS*(OA2+TS*(OA3+TS*(OA4+TS*OA5)))) + salt_surf*(OB0+TS*(OB1+TS*(OB2+TS*OB3))) + OC0*salt_surf*salt_surf
         # Convert from ml/l to mmol/m3
        O2satu = 1000./22.3916 * np.exp(AA) # mmol/m3

        ###################################################################
        ##    GET VALUES IN EACH SUB-BASIN AND SAVE IN INDIVIDUAL FILE   ##
        ###################################################################

        for basin in basins: # loop through basins: 

            # get indices for the basin
            jj, ii = basin_indices[basin]

            # get storage term
            tmp_zrho = zrho[:,jj,ii] # in domain
            tmp_DOV = Oxy[:,jj,ii] * vol[:,jj,ii]
            # ret_DOvol_surf.append(np.nansum(tmp_DOV[ix_shallow]))
            # ret_DOvol_deep.append(   np.nansum(tmp_DOV[ix_deep]))
            ret_DOvol = np.nansum(tmp_DOV)

            # get photosynthesis, nitrification, and respiration terms
            ret_photo = np.nansum(Oxy_pro[:,jj,ii])
            ret_nitri = np.nansum(Oxy_nitri[:,jj,ii])
            ret_respi = np.nansum(Oxy_remi[:,jj,ii])

            # get sediment oxygen demand
            # ret_sod.append(np.nansum(NH4_gain_flux[jj,ii] * 106/16))    # mmol O2/hr  
            ret_sod = np.nansum(NH4_gain_flux[jj,ii] * 106/16)    # mmol O2/hr  

            # get O2 gas exchange
            # ret_airsea.append(np.nansum(cff3[jj,ii] * (O2satu[jj,ii]-Oxy_surf[jj,ii]) * area[jj,ii]))
            ret_airsea = np.nansum(cff3[jj,ii] * (O2satu[jj,ii]-Oxy_surf[jj,ii]) * area[jj,ii])

            # get dataframe for saving
            if cnt == 0:
                # start data
                df_dict[basin]['DO*V [mmol]'] = [ret_DOvol]
                df_dict[basin]['photo [mmol/hr]'] = [ret_photo]
                df_dict[basin]['nitri [mmol/hr]'] = [ret_nitri]
                df_dict[basin]['respi [mmol/hr]'] = [ret_respi]
                df_dict[basin]['SOD [mmol/hr]'] = [ret_sod]
                df_dict[basin]['airsea [mmol/hr]'] = [ret_airsea]
            else:
                # get temp dataframe
                df_tmp = pd.DataFrame()
                df_tmp['DO*V [mmol]'] = [ret_DOvol]
                df_tmp['photo [mmol/hr]'] = [ret_photo]
                df_tmp['nitri [mmol/hr]'] = [ret_nitri]
                df_tmp['respi [mmol/hr]'] = [ret_respi]
                df_tmp['SOD [mmol/hr]'] = [ret_sod]
                df_tmp['airsea [mmol/hr]'] = [ret_airsea]
                # append data
                df_dict[basin] = pd.concat([df_dict[basin],df_tmp])
                # reset index
                df_dict[basin].reset_index(drop=True, inplace=True)


        cnt += 1
        # t.append(ds.ocean_time.values)
        ds.close()
    dt00 = dt00 + timedelta(days=1)

for basin in basins: #for station in stations:
    # get dataframe for saving
    df = df_dict[basin]
    # save to pickle file
    Lfun.make_dir(out_dir/basin)
    df.to_pickle(out_dir / basin / (gtagex + '_' + ds0 + '_' + ds1 + '.p'))
