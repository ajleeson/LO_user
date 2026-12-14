"""
plot monthly mean scatter plots
"""
import numpy as np
import matplotlib.pylab as plt
from matplotlib import colormaps
from matplotlib.colors import ListedColormap
import pandas as pd

from scipy.stats import pearsonr
from scipy.linalg import lstsq


# monthly means values of DOin, DOdeep, Tflush, and percent hypoxic volume
inlet_monthly_means = pd.read_csv('inlet_monthly_means_oxycline.csv')
monthly_mean_strat = pd.read_csv('inlet_monthly_means_density_diff.csv')

plt.close('all')

# initialize figure
fig, ax = plt.subplots(2, 2, figsize=(9, 9))
ax = ax.ravel()

# define colormap for Tflush and DO concentration
cmap_temp = colormaps['gnuplot2_r'].resampled(256)
cmap_tflush = ListedColormap(cmap_temp(np.linspace(0.12, 0.8, 256)))# get range of colormap
cmap_oxy = ListedColormap(cmap_temp(np.linspace(0.12, 0.8, 256)))# get range of colormap


#########################################################
##     Panel (a): DOin vs. strat    ##
#########################################################

# format figure
ax[0].set_title('(a) All thirteen inlets', size=14, loc='left', fontweight='bold')
ax[0].tick_params(axis='x', labelrotation=30)
ax[0].grid(True,color='silver',linewidth=1,linestyle='--',axis='both')
ax[0].tick_params(axis='both', labelsize=12)
ax[0].set_ylabel(r'Monthly mean DO$_{in}$ [mg L$^{-1}$]', fontsize=12)
ax[0].set_xlabel(r'Monthly mean $\rho_{bottom} - \rho_{surface}$ [kg m$^{-3}$]', fontsize=12)
# plot
ax[0].scatter(monthly_mean_strat['bot-top density [kg/m3]'],inlet_monthly_means['DOin(mg/L)'],
                    s=60, color='navy', alpha=0.5, zorder=5)


# -----------------multiple regression ----------------

# create array of predictors
mean_DOin = inlet_monthly_means['DOin(mg/L)']
mean_strat = monthly_mean_strat['bot-top density [kg/m3]']
mean_Tflush = inlet_monthly_means['Tflush(days)']

# calculate r^2 and p value
r,p = pearsonr(mean_strat,mean_DOin)
print('\n===============================================')
print('DO_in dependence on strat')
print('   r = {}'.format(r))
print('   R^2 = {}'.format(r**2))
print('   p = {}'.format(p))
print('===============================================\n')

#########################################################
##    Panel (b): Tflush vs. strat    ##
#########################################################

# format figure
ax[1].set_title('(a) All thirteen inlets', size=14, loc='left', fontweight='bold')
ax[1].tick_params(axis='x', labelrotation=30)
ax[1].grid(True,color='silver',linewidth=1,linestyle='--',axis='both')
ax[1].tick_params(axis='both', labelsize=12)
ax[1].set_ylabel(r'Monthly mean T$_{flush}$ [days]', fontsize=12)
ax[1].set_xlabel(r'Monthly mean $\rho_{bottom} - \rho_{surface}$ [kg m$^{-3}$]', fontsize=12)
# plot
ax[1].scatter(monthly_mean_strat['bot-top density [kg/m3]'],inlet_monthly_means['Tflush(days)'],
                    s=60, color='navy', alpha=0.5, zorder=5)


# -----------------multiple regression ----------------

# create array of predictors
mean_DOin = inlet_monthly_means['DOin(mg/L)']
mean_strat = monthly_mean_strat['bot-top density [kg/m3]']
mean_Tflush = inlet_monthly_means['Tflush(days)']

# calculate r^2 and p value
r,p = pearsonr(mean_strat,mean_Tflush)
print('\n===============================================')
print('T_flush dependence on strat')
print('   r = {}'.format(r))
print('   R^2 = {}'.format(r**2))
print('   p = {}'.format(p))
print('===============================================\n')

#########################################################
##    Panel (c): Qin vs. strat    ##
#########################################################

mean_Qin = inlet_monthly_means['Qin(m3/s)']

# format figure
ax[2].set_title('(c) All thirteen inlets', size=14, loc='left', fontweight='bold')
ax[2].tick_params(axis='x', labelrotation=30)
ax[2].grid(True,color='silver',linewidth=1,linestyle='--',axis='both')
ax[2].tick_params(axis='both', labelsize=12)
ax[2].set_ylabel(r'Monthly mean Q$_{in}$ [m$^3$ s$^{-1}$]', fontsize=12)
ax[2].set_xlabel(r'Monthly mean $\rho_{bottom} - \rho_{surface}$ [kg m$^{-3}$]', fontsize=12)
ax[2].scatter(monthly_mean_strat['bot-top density [kg/m3]'], mean_Qin,
              s=60, color='navy', alpha=0.5, zorder=5)

# calculate correlation
r, p = pearsonr(mean_strat, mean_Qin)
print('\n===============================================')
print('Q_in dependence on strat')
print('   r = {}'.format(r))
print('   R^2 = {}'.format(r**2))
print('   p = {}'.format(p))
print('===============================================\n')

#########################################################
##    Panel (d): 1/Qin vs. strat    ##
#########################################################

inverse_qin = 1 / inlet_monthly_means['Qin(m3/s)']

# format figure
ax[3].set_title('(d) All thirteen inlets', size=14, loc='left', fontweight='bold')
ax[3].tick_params(axis='x', labelrotation=30)
ax[3].grid(True,color='silver',linewidth=1,linestyle='--',axis='both')
ax[3].tick_params(axis='both', labelsize=12)
ax[3].set_ylabel(r'Monthly mean 1/Q$_{in}$ [s m$^{-3}$]', fontsize=12)
ax[3].set_xlabel(r'Monthly mean $\rho_{bottom} - \rho_{surface}$ [kg m$^{-3}$]', fontsize=12)
ax[3].scatter(monthly_mean_strat['bot-top density [kg/m3]'], inverse_qin,
              s=60, color='navy', alpha=0.5, zorder=5)

# calculate correlation
r, p = pearsonr(mean_strat, inverse_qin)
print('\n===============================================')
print('1/Q_in dependence on strat')
print('   r = {}'.format(r))
print('   R^2 = {}'.format(r**2))
print('   p = {}'.format(p))
print('===============================================\n')

plt.tight_layout()
plt.show()