import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
import glob
import matplotlib.dates as mdates

pathData = '/archive/meteo/external-obs/juelich/'
band='X'
if band == 'X':
	joyrad = 'joyrad10'
	pathJoyrad = pathData + 'campaign_aux_data/tripex-pol/{}/resampled/'.format(joyrad)

elif band == 'Ka':
	joyrad = 'joyrad35'
	pathJoyrad = pathData + 'campaign_aux_data/tripex-pol/{}/resampled/'.format(joyrad)

data = pd.read_csv('offset_{band}_Band_single_cases.csv'.format(band=band))
print(data)
dates = pd.read_csv('days4calibration.txt',delimiter=' ')
print(dates)
#dates = dates.drop(index=3)
#data = data.drop(index=3)
fig,ax = plt.subplots(figsize=(10,5),constrained_layout=True)
ax.plot(data.mid_time.values,data.offset_calc_median.values,marker='.',label='mean:{:.2f}'.format(np.mean(data.offset_calc_median.values)),lw=2)
ax.set_ylabel('Ze offset [dB]',fontsize=20)
#ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y%m%d"))
ax.tick_params(labelsize=20)
ax.legend()
plt.savefig('offset_radar_pars_{band}_Band_single_cases.png'.format(band=band))   
plt.close()      
fig,ax = plt.subplots(nrows=5,figsize=(15,15),constrained_layout=True)
for i,tstart,tend in zip(range(len(dates)),dates.dateStart.values,dates.dateEnd.values):
    tstart = pd.to_datetime(tstart,format='%Y%m%d_%H%M'); tend = pd.to_datetime(tend,format='%Y%m%d_%H%M')
    print(tstart,tend)
    if tstart.strftime('%Y%m%d') == tend.strftime('%Y%m%d'):
        if band in 'XKa':
            radarfiles = sorted(glob.glob('{path}{date}_mon_{joyrad}.nc'.format(path=pathJoyrad,date=tstart.strftime('%Y%m%d'),joyrad=joyrad)))
        else:
            radarfiles = sorted(glob.glob('{path}{date}_ZEN_moments_wband_scan.nc'.format(path=pathRes,date=tstart.strftime('%Y%m%d'))))
                                                                        
    else:
        if band in 'XKa':
            radarfiles = ['{path}{date}_mon_{joyrad}.nc'.format(path=pathJoyrad,date = d.strftime('%Y%m%d'),joyrad=joyrad) for d in [tstart,tend]] 
        else:
            radarfiles = ['{path}{date}_ZEN_moments_wband_scan.nc'.format(path=pathRes,date = d.strftime('%Y%m%d')) for d in [tstart,tend]] 
                                                                            
    radardata = xr.open_mfdataset(radarfiles,combine='by_coords')
    radardata = radardata.sel(time=slice(tstart,tend))
    p = ax[i].pcolormesh(radardata.time,radardata.range*1e-3,radardata.Zg.T,shading='nearest',cmap='turbo',vmin=-30,vmax=30)
    cb = plt.colorbar(p,ax=ax[i],pad=0.01)
    cb.set_label('Ze [dBZ]',fontsize=20)
    cb.ax.tick_params(labelsize=20)
    if tstart.strftime('%Y%m%d') == tend.strftime('%Y%m%d'):
        ax[i].set_title('{}'.format(tstart.strftime('%Y%m%d')),fontsize=20)
    else:
        ax[i].set_title('{}-{}'.format(tstart.strftime('%Y%m%d'),tend.strftime('%Y%m%d')),fontsize=20)

fig.supylabel('Height [km]',fontsize=20)   
for a in ax:
    a.tick_params(labelsize=20)
    plt.setp(a.xaxis.get_majorticklabels(), horizontalalignment='center')
    a.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    a.set_ylim([0,10])
plt.savefig('X_band_calibration_periods_Ze.png')
plt.close() 

  
