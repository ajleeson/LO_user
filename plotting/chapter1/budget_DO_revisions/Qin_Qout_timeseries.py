"""
plot Qin - Qout time series
"""
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pylab as plt
import pandas as pd

plt.close('all')

##########################################################
##                    Read in data                      ##
##########################################################

print('Reading data...')

timeseries = pd.read_csv(
    Path(__file__).with_name('Qin_Qout_mgL_30dayHanning.csv')
)
date = pd.to_datetime(timeseries['date'])
inlets = timeseries.columns.drop('date')

# yearday of decline period (July 15 through September 15)
minday = 194
maxday = 256

###########################################################
##                 Qin - Qout time series                ##
##########################################################

# initialize figure
fig, ax = plt.subplots(figsize=(7, 4))

# format grid
ax.tick_params(axis='x', labelrotation=30)
loc = mdates.MonthLocator(interval=1)
ax.xaxis.set_major_locator(loc)
ax.xaxis.set_major_formatter(mdates.DateFormatter('%b'))
ax.grid(True, color='silver', linewidth=1, linestyle='--', axis='both')
ax.tick_params(axis='both', labelsize=12)
ax.set_title(r'2017', fontsize=14, fontweight='bold', loc='left')

# add decline period
ax.axvline(date.iloc[minday], color='teal', alpha=0.5)
ax.axvline(date.iloc[maxday], color='teal', alpha=0.5)
ax.axvspan(date.iloc[minday], date.iloc[maxday],
           alpha=0.3, color='paleturquoise')

# plot the time series for each inlet
for inlet in inlets:
    inlet_values = timeseries[inlet]
    ax.plot(date, inlet_values, linewidth=3, color='white', alpha=0.5)
    ax.plot(date, inlet_values, linewidth=2, color='black', alpha=0.5)

# format labels
ax.set_xlim([date.iloc[0], date.iloc[-1]])
ax.set_ylabel(r'Q$_{in}$ - Q$_{out}$ [m$^3$ s$^{-1}$]', fontsize=12)

plt.show()
