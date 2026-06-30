'''
Plot case studie for paper. 
This takes the 30 minute average around a radiosonde ascent and plots the profiles of all relevant moments. The spectra are NOT averaged, rather, the spectrum closest in time to the launch time of the radiosonde is taken. This is because averaging Doppler spectra smoothes out any microphysical information. (I PLOTTED THIS DIFFERENTLY BEFORE, CAREFUL!)
Author: Leonie von Terzi
'''

import matplotlib.pyplot as plt
import xarray as xr
import pandas as pd
import numpy as np
import glob
import os
import matplotlib as mpl
import matplotlib.dates as mdates
#from matplotlib import mp
#from matplotlib.colors import ListedColormap
import string
import plotRoutines as plot
from string import ascii_lowercase
import pickle

date2start = '20220206'#'20220206'
date2end = '20220206'#'20220206'
dateStart = pd.to_datetime(date2start); dateEnd = pd.to_datetime(date2end)
dateList = pd.date_range(dateStart, dateEnd,freq='d')

#- define all paths to data:
pathData = '/archive/meteo/external-obs/juelich/' #'/scratch/l/L.Terzi/campaign_aux_data/'
pathPro = pathData+'tripex-pol-scan/processed_data//' # this contains the regridded and dealized spectra
pathRes = pathData + 'campaign_aux_data/tripex-pol-scan/wband_scan/resampled/' # this contains resampled moments of w-band

timesel = pd.to_datetime('20220206 04:21:41')#- time at which radiosonde was launched #'20220210 18:50:59') #('20220206 04:21:41') #('20220215 19:43:55')
timemin = timesel - pd.offsets.Minute(15) # define time period in which to average data:
timemax = timesel + pd.offsets.Minute(15)
timeminCEL = timesel-pd.offsets.Minute(15)
timemaxCEL = timesel+pd.offsets.Minute(15)
#quit()

# which times do I need to open? Data is usually saved in hourly files, so sometimes if I want to make average in half an hour it could be split up in two files
times2open = [timesel.strftime('%Y%m%d_%H')]#,(timesel + pd.offsets.Hour(1)).strftime('%Y%m%d_%H')] #timesel.strftime('%Y%m%d_%H')


# open constant elevation file LV1, this has KDP and ZDR in it
dataLV1CEL = xr.open_dataset('{path}{date}_CEL_moments_wband_scan.nc'.format(path=pathRes,date=timesel.strftime('%Y%m%d')))
#quit()
#- now open the constant elevation spectra file
files = ['{path}/{year}/{month}/{day}/{datestr}_CEL_regridded_LV0.nc'.format(path=pathPro,year=timesel.strftime('%Y'),month = timesel.strftime('%m'),
																											day = timesel.strftime('%d'),
																											datestr = d) for d in times2open]
#print(glob.glob(files))
dataCEL = xr.open_dataset(files[0])#,combine='by_coords')


# find all regridded zenith files and open it (this is LV0 file so it containes the spectra)
files = ['{path}/{year}/{month}/{day}/{datestr}_ZEN_regridded_LV0.nc'.format(path=pathPro,year=timesel.strftime('%Y'),month = timesel.strftime('%m'),
																											day = timesel.strftime('%d'),
																											datestr = d) for d in times2open] 
dataZEN = xr.open_dataset(files[0])#,combine='by_coords')

# open the LV2 data (zenith data, radar moments and attenuation correction. Necessary for DWR)
dataZENLV2 = xr.open_dataset('{path}/{year}/{month}/{day}/{year}{month}{day}_tripex_pol_scan_3fr_lv2.nc'.format(path=pathPro,year=timesel.strftime('%Y'),month = timesel.strftime('%m'),day = timesel.strftime('%d')))
dataZENLV2['DWR_KaW'] = dataZENLV2.Ze.sel(freq=35.5e9) - dataZENLV2.Ze.sel(freq=94e9)
dataZENLV2['DWR_XKa'] = dataZENLV2.Ze.sel(freq=9.6e9) - dataZENLV2.Ze.sel(freq=35.5e9)

#- apply offset and attenuation correction also to spectrum
dataZEN['sZeH'] =  10*np.log10(dataZEN.sZeH) + dataZENLV2.calibration_offset.reindex({'time':dataZEN.time},method='nearest') + dataZENLV2.offsetMean.reindex({'time':dataZEN.time},method='nearest') + dataZENLV2.atm_att_2way.reindex({'time':dataZEN.time},method='nearest')

#- open Radiosonde file and regrid it to have the same height coordinate as the radar files
radiosonde = xr.open_dataset('{path}tripex-pol-scan/Radiosondes/{date}.nc'.format(path=pathData,date = timesel.strftime('%Y%m%d_%H%M%S')))
radiosonde['Time'] = radiosonde.Height#radiosonde.assign_corrds({'time':dataradiosonde.Altitude})
dataRa = radiosonde.drop('Height').rename({'Time':'Height'})
#dataRa = dataRa.rolling(Height=80,min_periods=1,center=True).mean()
dataRa['Height'] = dataRa.Height -111
dataRaindex = dataRa.reindex({'Height':dataZENLV2.range.values},method='nearest')
Temp = dataRaindex.Temperature-273.15
dataCEL['sZDRmax'] = dataCEL.sZDR.max(dim='Vel')

# select measurement closest to time of radiosonde launch: (I did that for some tests, not necessary for all variables anymore, just for the spectra)
sZesel = dataZEN.sZeH.sel(freq=35.5e9).dropna(dim='time',how='all').sel(time=timesel,method='nearest')
sZDRsel = dataCEL.sZDR_rot.sel(freq=94e9).dropna(dim='time',how='all').sel(time=timesel-pd.offsets.Minute(10),method='nearest')
vel_rot = dataCEL.vel_rot


dataZENLV2mean = dataZENLV2.sel(time=slice(timemin,timemax)).quantile([0.1, 0.5, 0.9],dim='time')
dataCELLV1mean = dataLV1CEL.sel(time=slice(timeminCEL,timemaxCEL)).quantile([0.1, 0.5, 0.9],dim='time')
#- not needed, just special kind of colormap
#cmap = cm.managua.copy()
#cmap_r = reverse_colormap(cmap)
#cmap.set_extremes(under='bisque', over='Grey') #under='yellow', 
cmap = 'turbo'
# Load the HomeyerRainbow colormap
# with open('../plotting/homeyer_rainbow.pkl', 'rb') as f:
#     cmap_homeyer = pickle.load(f)

# # You can use it anywhere in your code now
# cmap = cmap_homeyer  # or rename to whatever you like
#cmap_r.set_extremes(over='bisque',under='Grey') #over='yellow', 
dataZENLV2mean['Temp'] = Temp.rename({'Height':'range'})
dataCELLV1mean['Temp'] = Temp.rename({'Height':'height'})

fig,ax = plt.subplots(ncols=3,nrows=2,figsize=(15,10),sharey=True,constrained_layout=True)
#- plot Ze profile in first panel
ax[0,0].plot(dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.5).values,Temp.values,color='C0',lw=2)#,alpha=0.3)
ax[0,0].fill_betweenx(Temp.values,dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.1).values,dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.9).values,color='C0',alpha=0.2)#,alpha=0.09)
ax[0,0].set_xlabel('Ze [dBz]',fontsize=22)
ax[0,0].set_ylabel('T [°C]',fontsize=22)
ax[0,0].set_xlim([-30,20])
ax[0,0].set_xticks([-30,-20,-10,0,10,20])
ax1 = ax[0,0].twiny()

#- plot MDV profile in first panel with second x-axis
ax1.plot(dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.5),Temp,color='C1',lw=2)#,alpha=0.2)
ax1.fill_betweenx(Temp.values,dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.1).values,dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.9).values,color='C1',alpha=0.2)
ax1.set_xlabel(r'MDV [ms$^{-1}$]',fontsize=22,color='C1')
ax1.set_xlim([-1.1,0])
ax1.tick_params(axis='both', which='major', labelsize=20,labelcolor='C1',color='C1')
ax1.set_xticks([-1,-0.75,-0.5,-0.25,0])

#- plot the DWRs
ax[0,1].plot(dataZENLV2mean.DWR_KaW.sel(quantile=0.5),Temp,color='C0',lw=2,label=r'DWR$_{\rm KaW}$')#,alpha=0.2)
ax[0,1].fill_betweenx(Temp.values,dataZENLV2mean.DWR_KaW.sel(quantile=0.1).values,dataZENLV2mean.DWR_KaW.sel(quantile=0.9).values,color='C0',alpha=0.2)
ax[0,1].plot(dataZENLV2mean.DWR_XKa.sel(quantile=0.5),Temp,color='C1',lw=2,label=r'DWR$_{\rm XKa}$')#,alpha=0.2)
ax[0,1].fill_betweenx(Temp.values,dataZENLV2mean.DWR_XKa.sel(quantile=0.1).values,dataZENLV2mean.DWR_XKa.sel(quantile=0.9).values,color='C1',alpha=0.2)
ax[0,1].set_xlabel('DWR [dB]',fontsize=22)
ax[0,1].legend(fontsize=18,loc='upper right')
ax[0,1].set_xlim([-1,8])
ax[0,1].set_xticks([0,2,4,6,8])

# plot the spectrogram
SpecKa = sZesel.where(sZesel > -31)#10**(-37/10))
p = ax[0,2].pcolormesh(SpecKa.Vel.values,
						  Temp.values,
						  SpecKa.values,#(10*np.log10(SpecKa)).values,
						  cmap=cmap,vmin=-30,vmax=10)#,alpha=0.2)
from matplotlib.patches import Rectangle
rect = Rectangle((-0.5, -15.1), 0.6, 5, linewidth=3, edgecolor='magenta', facecolor='none')
ax[0,2].add_patch(rect)
cb = plt.colorbar(p,ax=ax[0,2],pad=0.02,aspect=20,extend='both')#,ticks=v1)
cb.set_label('sZe [dBz]',fontsize=18)
cb.ax.tick_params(labelsize=16)
cb.set_ticks([-30,-20,-10,0,10])
#ax[1,1].set_ylabel('')
ax[0,2].set_xlabel(r'v$_{\rm Doppler}$ [ms$^{-1}$]',fontsize=22)
ax[0,2].set_xlim([-2.6,1.1])
ax[0,2].set_xticks([-2,-1,0,1])

#- plot KDP
ax[1,0].plot(dataCELLV1mean.KDP.sel(quantile=0.5).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.5))),Temp,lw=2,color='C0')#,alpha=0.2)
ax[1,0].fill_betweenx(Temp.values,dataCELLV1mean.KDP.sel(quantile=0.1).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.1))).values,dataCELLV1mean.KDP.sel(quantile=0.9).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.9))).values,color='C0',alpha=0.2)
ax[1,0].set_xlabel(r'KDP [°km$^{-1}$]',fontsize=22)
ax[1,0].set_xlim([-0.25,4])
ax[1,0].set_xticks([0,1,2,3,4])
ax[1,0].set_ylabel('T [°C]',fontsize=22)

#- plot ZDR and sZDRmax
ax[1,1].plot(dataCELLV1mean.ZDR.sel(quantile=0.5).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.5))),Temp,lw=2,color='C0',label='ZDR')#,alpha=0.2)
ax[1,1].fill_betweenx(Temp.values,dataCELLV1mean.ZDR.sel(quantile=0.1).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.1))).values,dataCELLV1mean.ZDR.sel(quantile=0.9).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.9))).values,color='C0',alpha=0.2)
ax[1,1].plot(dataCELLV1mean.sZDRmax.sel(quantile=0.5),Temp,lw=2,color='C1',label=r'sZDR$_{\rm max}$')#,alpha=0.2)
ax[1,1].fill_betweenx(Temp.values,dataCELLV1mean.sZDRmax.sel(quantile=0.1).values,dataCELLV1mean.sZDRmax.sel(quantile=0.9).values,color='C1',alpha=0.2)
ax[1,1].set_xlabel('ZDR [dB]',fontsize=22)#,color='grey'
ax[1,1].legend(fontsize=18)
ax[1,1].set_xlim([0,5])
ax[1,1].set_xticks([0,1,2,3,4,5])

#- plot sZDR
p = ax[1,2].pcolormesh(vel_rot.values-0.05,
		              Temp.values,
		              #dataCEL.sZDR_rot.values,
		              sZDRsel.values,
		              vmin=0,vmax=5,
		              cmap=cmap)#,alpha=0.2)

cb = plt.colorbar(p,ax=ax[1,2],pad=0.02,aspect=20,extend='both')#,ticks=v1)
cb.set_label('sZDR [dB]',fontsize=18)
cb.ax.tick_params(labelsize=16)
cb.set_ticks([0,1,2,3,4,5])
ax[1,2].set_ylabel('')
ax[1,2].set_xlabel(r'v$_{\rm Doppler}$ [ms$^{-1}$]',fontsize=22)
ax[1,2].set_xlim([-2,0.05])
ax[1,2].set_xticks([-2,-1,0])


for a,let in zip(ax.flatten(),ascii_lowercase):
	plot.setlabel(a,'({})'.format(let),prop={'size':24})
	a.grid()
	a.set_title('')
	a.set_ylim([0,-51])
	a.tick_params(axis='both', which='major', labelsize=20)
filePathName = '{date}_profiles_noshading_turbo'.format(date=timesel.strftime('%Y%m%d_%H%M%S'))
print(filePathName)
#plt.tight_layout()    
plt.savefig('plots/'+filePathName+'.png',bbox_inches='tight',dpi=300)
#plt.savefig(filePathName+'.pdf',bbox_inches='tight',dpi=300)
plt.close()
quit()

