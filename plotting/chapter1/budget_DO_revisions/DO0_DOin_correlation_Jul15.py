"""
plot monthly mean DO time series
"""
import matplotlib.pylab as plt
import matplotlib.dates as mdates
import numpy as np
import pandas as pd
import pytz
from scipy.stats import pearsonr

plt.close('all')


def get_dt_local(dt, tzl='US/Pacific'):
    # take a model datetime (assumed to be UTC) and return local datetime
    tz_utc = pytz.timezone('UTC')
    tz_local = pytz.timezone(tzl)
    dt_utc = dt.replace(tzinfo=tz_utc)
    dt_local = dt_utc.astimezone(tz_local)
    return dt_local

##########################################################
##                    Read in data                      ##
##########################################################

print('Reading data...')

# DO time series in each inlet (30-day Hanning window applied)
terminletDO_timeseries = pd.read_csv('terminletDO_mgL_NoHanning.csv')

DOin_timeseries = pd.read_csv('DOin_mgL_NoHanning.csv')

# list of all inlet names
inlets = ['crescent', 'penn', 'portsusan', 'holmes', 'dabob', 'dyes',
           'sinclair', 'lynchcove', 'case', 'carr', 'quartermaster',
             'commencement', 'elliott']

##########################################################
##   Get dates for analysis (2017.01.02 to 2017.12.30)  ##
##########################################################

year = '2017'

# set up dates
startdate = year + '.01.01'
enddate = year + '.12.31'
enddate_hrly = str(int(year)+1)+'.01.01 00:00:00'

# create time_vector
dates_hrly = pd.date_range(start= startdate, end=enddate_hrly, freq= 'h')
dates_local_hrly = [get_dt_local(x) for x in dates_hrly]

# yearday of decline period (July 15 through September 15)
minday = 194
maxday = 256

###########################################################
##          Panel (a): average DO in all inlets         ## 
##########################################################

# initialize figure
fig = plt.figure(figsize=(7, 4))
outer = fig.add_gridspec(nrows=2, ncols=2, width_ratios=[1.15, 1],
                         hspace=0.15, wspace=0.2)
ax = {}
ax['DOinlet'] = fig.add_subplot(outer[0, 0])
ax['DOin'] = fig.add_subplot(outer[1, 0], sharex=ax['DOinlet'])
ax['DOinlet'].tick_params(axis='x', labelbottom=False)
ax['DOin'].tick_params(axis='x', labelbottom=True)
ax['DO0vsDOin'] = fig.add_subplot(outer[:, 1])
ax['DO0vsDOin'].set_box_aspect(1)

# get time vector
date = pd.to_datetime(terminletDO_timeseries['date'])

# format grid
ax['DOinlet'].grid(True,color='silver',linewidth=1,linestyle='--',axis='both')
ax['DOinlet'].tick_params(axis='both', labelsize=12)
ax['DOinlet'].set_title(r'DO$_{inlet}$',fontsize=14,fontweight='bold',loc='left')
# add decline period
ax['DOinlet'].axvline(date[minday],0,12,color='teal',alpha=0.5)
ax['DOinlet'].axvline(date[maxday],0,12,color='teal',alpha=0.5)
ax['DOinlet'].axvspan(date[minday],date[maxday],
            alpha=0.3, color='paleturquoise')
# add 5 days around decline period
ax['DOinlet'].axvline(date[minday-2],0,12,color='crimson',alpha=0.5)
ax['DOinlet'].axvline(date[minday+2],0,12,color='crimson',alpha=0.5)
ax['DOinlet'].axvspan(date[minday-2],date[minday+2],
            alpha=0.3, color='red')
# loop through inlets
for i,inlet in enumerate(inlets):
    inlet_DO_alltime = terminletDO_timeseries[inlet]
    ax['DOinlet'].plot(date,inlet_DO_alltime,linewidth=3,color='white',alpha=0.5)
    ax['DOinlet'].plot(date,inlet_DO_alltime,linewidth=2,color='black',alpha=0.5)

# format labels
ax['DOinlet'].set_xlim([dates_local_hrly[0],dates_local_hrly[-2]])
ax['DOinlet'].set_ylim([0,12])
ax['DOinlet'].set_ylabel(r'DO$_{inlet}$ [mg L$^{-1}$]',fontsize=12)

###########################################################
##         Panel (b): Inflowing DO to the inlets        ## 
##########################################################

# format grid
ax['DOin'].tick_params(axis='x', labelrotation=30)
loc = mdates.MonthLocator(interval=1)
ax['DOin'].xaxis.set_major_locator(loc)
ax['DOin'].xaxis.set_major_formatter(mdates.DateFormatter('%b'))
ax['DOin'].grid(True,color='silver',linewidth=1,linestyle='--',axis='both')
ax['DOin'].tick_params(axis='both', labelsize=12)
ax['DOin'].set_title(r'DO$_{in}$',fontsize=14,fontweight='bold',loc='left')
# add decline period
ax['DOin'].axvline(date[minday],0,12,color='teal',alpha=0.5)
ax['DOin'].axvline(date[maxday],0,12,color='teal',alpha=0.5)
ax['DOin'].axvspan(date[minday],date[maxday],
            alpha=0.3, color='paleturquoise')
# add 5 days around decline period
ax['DOin'].axvline(date[minday-2],0,12,color='crimson',alpha=0.5)
ax['DOin'].axvline(date[minday+2],0,12,color='crimson',alpha=0.5)
ax['DOin'].axvspan(date[minday-2],date[minday+2],
            alpha=0.3, color='red')
# loop through inlets
for i,inlet in enumerate(inlets):
    inlet_DO_alltime = DOin_timeseries[inlet]
    ax['DOin'].plot(date,inlet_DO_alltime,linewidth=3,color='white',alpha=0.5)
    ax['DOin'].plot(date,inlet_DO_alltime,linewidth=2,color='black',alpha=0.5)

# format labels
ax['DOin'].set_xlim([dates_local_hrly[0],dates_local_hrly[-2]])
ax['DOin'].set_ylim([0,12])
ax['DOin'].set_ylabel(r'DO$_{in}$ [mg L$^{-1}$]',fontsize=12)


###########################################################
##          Panel (c): DOin vs. DO0 correlation.        ## 
##########################################################

DO0_allinlets = []
DOin_allinlets = []

# loop through inlets
for i,inlet in enumerate(inlets):
    # average 5-days around start of decrease period
    DO0 = np.nanmean(terminletDO_timeseries[inlet][minday-2:minday+3])
    DOin_0 = np.nanmean(DOin_timeseries[inlet][minday-2:minday+3])
    ax['DO0vsDOin'].scatter(DO0,DOin_0,s=80,edgecolor='crimson',color='red',alpha=0.5)
    # add values to list
    DO0_allinlets.append(DO0)
    DOin_allinlets.append(DOin_0)

# format labels
lims = [0,12]
ticks = np.arange(0, 13, 2)
ax['DO0vsDOin'].set_xlim(lims)
ax['DO0vsDOin'].set_ylim(lims)
ax['DO0vsDOin'].set_xticks(ticks)
ax['DO0vsDOin'].set_yticks(ticks)
ax['DO0vsDOin'].set_ylabel(r'DO$_{inlet}$ at start of decrease period',fontsize=12)
ax['DO0vsDOin'].set_xlabel(r'DO$_{in}$ at start of decrease period',fontsize=12)
ax['DO0vsDOin'].plot(lims,lims, color='black',linewidth=0.5)

# calculate correlation
r,p = pearsonr(DO0_allinlets,DOin_allinlets)
ax['DO0vsDOin'].text(0.55,0.2,'R = {}\np = {}'.format(round(r,2),round(p,6)), fontsize=12, color='gray',
                transform=ax['DO0vsDOin'].transAxes, zorder=6, va='top', ha='left')

ax['DO0vsDOin'].grid(True,color='silver',linewidth=1,linestyle='--',axis='both')
ax['DO0vsDOin'].tick_params(axis='both', labelsize=12, rotation=30)


plt.show()