'''
Plot case studie for ACP paper. 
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
from matplotlib import cm
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
import matplotlib.colors as colors
from string import ascii_lowercase
import plotRoutines as plot
from matplotlib.ticker import (MultipleLocator, AutoMinorLocator)
import pickle
#from cmcrameri import cm
#import postProcessSpectra as post
#import processData as pro
def calcOffset(data,var):
# this function calculates the right and left edge of the polarimetric dataset (so meaning that the vector we get here can be used to move the fast edge of the psectra to 0). This is needed, because since we are looking slanted, the Doppler velocities are influenced by the horizontal wind component as well ( so not just the vertical as it would be if we look zenith). Thespectra therefore looks more snake like and we don't have the actual information of the fall velocities of the particles. For now moving it to 0 is the easiest and cleanest way to deal with it. 
    vel = data.Vel.values
    spectra = data[var].values
    velMatrix = spectra/spectra*vel
    print(spectra.shape)
    #print(velMatrix)
    #quit()
    maxVel = np.nanmax(velMatrix,axis=1)
    minVel = np.nanmin(velMatrix,axis=1)
    
    minVelXR = xr.DataArray(minVel,
                            dims=('height'),
                            coords={'height':data.height})
    maxVelXR = xr.DataArray(maxVel,
                            dims=('height'),
                            coords={'height':data.height})
    vel2zero = data.Vel - maxVelXR
    	
    #for r in data.height:
    #	datasel = data[var].sel(height=r)
    #	#plt.plot(datasel.Vel,datasel)
    #	#plt.axvline(maxVelXR.sel(height=r),color='C1')
    #	#plt.axvline(minVelXR.sel(height=r),color='C1')
    #	plt.axvline(0,color='r')
    #	plt.plot(vel2zero.sel(height=r),datasel,c='C2')
    #	plt.show()
    	
    return maxVelXR,minVelXR,vel2zero

def reverse_colormap(colormap):
	return ListedColormap(colormap.colors[::-1])

def maskData(variable,flag,mask):
	return variable.where(~((flag.values >> mask) & 1).astype(bool))

moments=False
profiles=True

#dendriten Fall: 20220131 11:30:16
# Nadel Fall: 20220119 170229 (und 20220119 181718)

date2start = '20220205'
date2end = '20220206'
dateStart = pd.to_datetime(date2start); dateEnd = pd.to_datetime(date2end)
dateList = pd.date_range(dateStart, dateEnd,freq='d')

pathData = '/archive/meteo/external-obs/juelich/' #'/scratch/l/L.Terzi/campaign_aux_data/'
pathPro = pathData+'tripex-pol-scan/processed_data/' # this contains the regridded and dealized spectra
pathRes = pathData + 'campaign_aux_data/tripex-pol-scan/wband_scan/resampled/' # this contains resampled moments of w-band
#RadioFiles = glob.glob('{path}tripex-pol-scan/Radiosondes/*.nc'.format(path=pathData))

#for date in dateList:
	#date_hour = f.split('/')[-1].split('.')[0]
	#date = pd.to_datetime(date_hour,format='%Y%m%d_%H%M%S')
#print(date)
#date = dateStart
filesRadio = sorted([glob.glob(pathData+'tripex-pol-scan/Radiosondes/{date}*.nc'.format(date=date.strftime('%Y%m%d'))) for date in dateList])
print(filesRadio)
filesRadio = [x 
			 for xs in filesRadio
    		for x in xs
			]

if len(filesRadio)>0:
	#print(filesRadio)
	timesel = sorted([pd.to_datetime(f.split('/')[-1].split('.')[0],format='%Y%m%d_%H%M%S') for f in filesRadio])
	print(timesel)
	files = sorted([glob.glob('{path}{date}_CEL_moments_wband_scan.nc'.format(path=pathRes,date=date.strftime('%Y%m%d'))) for date in dateList])
	files = [x 
			 for xs in files
    		for x in xs
			]
	
	dataLV1CEL = xr.open_mfdataset(files)
	dataLV1CEL = dataLV1CEL.sel(time=slice(dateStart+pd.offsets.Hour(24),dateEnd+pd.offsets.Hour(12))).chunk(dict(time=-1))
	#print(dataLV1CEL)
	files = sorted([glob.glob('{path}{date}_ZEN_moments_wband_scan.nc'.format(path=pathRes,date=date.strftime('%Y%m%d'))) for date in dateList])
	files = [x 
			 for xs in files
    		for x in xs
			]
	#print(files)
	dataLV1ZEN = xr.open_mfdataset(files)
	dataLV1ZEN = dataLV1ZEN.sel(time=slice(dateStart+pd.offsets.Hour(24),dateEnd+pd.offsets.Hour(12))).chunk(dict(time=-1))
	files = sorted([glob.glob('{path}campaign_aux_data/tripex-pol/joyrad35/resampled/{date}_mon_joyrad35.nc'.format(path=pathData,date=date.strftime('%Y%m%d'))) for date in dateList])
	files = [x 
			 for xs in files
    		for x in xs
			]
	dataLV1ZENKa = xr.open_mfdataset(files)
	dataLV1ZENKa = dataLV1ZENKa.sel(time=slice(dateStart+pd.offsets.Hour(24),dateEnd+pd.offsets.Hour(12))).chunk(dict(time=-1))
	files = sorted([glob.glob('{path}campaign_aux_data/tripex-pol/joyrad10/resampled/{date}_mon_joyrad10.nc'.format(path=pathData,date=date.strftime('%Y%m%d'))) for date in dateList])
	files = [x 
			 for xs in files
    		for x in xs
			]
	#print(files)
	dataLV1ZENX = xr.open_mfdataset(files)
	dataLV1ZENX = dataLV1ZENX.sel(time=slice(dateStart+pd.offsets.Hour(24),dateEnd+pd.offsets.Hour(12))).chunk(dict(time=-1))
	files = sorted([glob.glob('{path}/{year}/{month}/{day}/*_ZEN_regridded_LV0.nc'.format(path=pathPro,year=date.strftime('%Y'),month = date.strftime('%m'), day = date.strftime('%d'))) for date in dateList])
	files = [x 
			 for xs in files
    		for x in xs
			]
	#files = sorted(glob.glob(files)) 
	print(files)
	Temp = xr.Dataset()
	for f in files:
		dataZEN = xr.open_dataset(f)
		Temp = xr.merge([Temp,dataZEN.temperature-273.15])
	print(Temp)
	Temp = Temp.sel(time=slice(dateStart+pd.offsets.Hour(24),dateEnd+pd.offsets.Hour(12))).chunk(dict(time=-1))
	files = sorted([glob.glob('{path}/{year}/{month}/{day}/{year}{month}{day}_tripex_pol_scan_3fr_lv2.nc'.format(path=pathPro,year=date.strftime('%Y'),month = date.strftime('%m'),day = date.strftime('%d'))) for date in dateList])
	files = [x 
			 for xs in files
    		for x in xs
			]
	dataZENLV2 = xr.open_mfdataset(files)
	dataZENLV2 = dataZENLV2.sel(time=slice(dateStart+pd.offsets.Hour(24),dateEnd+pd.offsets.Hour(12))).chunk(dict(time=-1))
	#quit()
	dataZENLV2['DWR_KaW'] = dataZENLV2.Ze.sel(freq=35.5e9) - dataZENLV2.Ze.sel(freq=94e9)
	dataZENLV2['DWR_XKa'] = dataZENLV2.Ze.sel(freq=9.6e9) - dataZENLV2.Ze.sel(freq=35.5e9)
	dataZENLV2['range'] = dataZENLV2.range*1e-3
	dataLV1CEL['height'] = dataLV1CEL['height']*1e-3
	dataLV1ZEN['range'] = dataLV1ZEN['range']*1e-3
	dataLV1ZENKa['range'] = dataLV1ZENKa['range']*1e-3
	dataLV1ZENKa['Zg'] = dataLV1ZENKa['Zg'].where(dataLV1ZENKa['Zg']>-37)#+3
	dataZENLV2['Ze'] = dataZENLV2['Ze'].where(dataZENLV2['Ze']>-37)#+3
	dataLV1ZENKa['VELg'] = dataLV1ZENKa['VELg'].where(dataLV1ZENKa['Zg']>-37)#+3
	dataLV1ZENX['range'] = dataLV1ZENX['range']*1e-3
	Temp['range'] = Temp['range']*1e-3
	
	#quit()
	#dataZEN['range'] = dataZEN['range']*1e-3
	#pos0 = date + pd.offsets.Hour(22) + pd.offsets.Minute(40)
	#pos0 = date + pd.offsets.Minute(10)
	DWRKaW = dataZENLV2['DWR_KaW'] #dataLV1ZENKa.Zg.reindex_like(dataLV1ZEN.Ze,method='nearest')-dataLV1ZEN.Ze
	DWRXKa = dataZENLV2.DWR_XKa
	sZDRmax = dataLV1CEL.sZDRmax.interpolate_na(dim='time',limit=400)
	fig,ax = plt.subplots(nrows=6,figsize=(12,16),sharex=True,constrained_layout=True) #12,10
	#cmap = cm.managua.copy()
	#cmap_r = reverse_colormap(cmap)
	#cmap.set_extremes(under='bisque', over='Grey') #under='yellow', 
	#cmap_r.set_extremes(over='bisque',under='Grey') #over='yellow', 
	cmap='turbo'
	cmap_r = 'turbo_r'
	bottom = cm.get_cmap('viridis',200)#'cubehelix',200)
	top = cm.get_cmap('autumn',100)
	bottom =  bottom(np.linspace(0, 1.0, 200))
	top = top(np.linspace(0, 1, 100))
	newcolors = np.vstack((bottom,
							top))
	cmap_vel = ListedColormap(newcolors)
	with open('../plotting/homeyer_rainbow.pkl', 'rb') as f:
		cmap_homeyer = pickle.load(f)

	cmap = cmap_homeyer  
	cmap_r = cmap.reversed()
	cmap = 'turbo'
	cmap_r = 'turbo_r'
	
	Ze = dataZENLV2.Ze.sel(freq=35.5e9).interpolate_na(dim='time',limit=170,method='nearest')
	MDV = dataZENLV2.MDV.sel(freq=35.5e9).interpolate_na(dim='time',limit=170,method='nearest')
	DWRKaW = DWRKaW.interpolate_na(dim='time',limit=100,method='nearest')
	DWRXKa = DWRXKa.interpolate_na(dim='time',limit=200,method='nearest')
	DWRKaW = maskData(DWRKaW.interpolate_na(dim='time',limit=100,method='nearest'),dataZENLV2.quality_flag_offset.sel(freq=94e9),15).dropna(dim='time',how='all')
	#print(dataZENLV2.time[0] in DWRKaW.time)
	#timeMissing = [t in DWRKaW.time for t in dataZENLV2.time]
	#print(timeMissing)
	#quit()
	radData = {'Ze':{'data':Ze,'axis':ax[0], 'lim':(-30,30),
						'cbLabel':'Ze [dBz]','cmap':cmap,'ticks':[-30,-15,0,15,30],'x':dataZENLV2.time,'y':dataZENLV2.range},
				'MDV':{'data':MDV,'axis':ax[1],'lim':(0,-2),
						'cbLabel':r'MDV [ms$^{-1}$]','cmap':cmap_r,'ticks':[0,-1,-2],'x':dataZENLV2.time,'y':dataZENLV2.range},
				'DWR_KaW':{'data':DWRKaW,'axis':ax[2], 'lim':(0,7),
							'cbLabel':r'DWR$_{\rm KaW}$ [dB]','cmap':cmap,'ticks':[0,2,4,6],'x':DWRKaW.time,'y':DWRKaW.range},
				'DWR_XKa':{'data':DWRXKa,'axis':ax[3], 'lim':(0,7),
							'cbLabel':r'DWR$_{\rm XKa}$ [dB]','cmap':cmap,'ticks':[0,2,4,6],'x':dataZENLV2.time,'y':dataZENLV2.range},
				'sZDRmax':{'data':sZDRmax,'axis':ax[4],'lim':(0,3),
							'cbLabel':r'sZDR$_{\rm max}$ [dB]','cmap':cmap,'ticks':[0,1,2,3],'x':dataLV1CEL.sZDRmax.interpolate_na(dim='time',limit=100,method='nearest').time,'y':dataLV1CEL.height},
				'KDP':{'data':dataLV1CEL.KDP.interpolate_na(dim='time',limit=200,method='nearest').where(~np.isnan(sZDRmax)),'axis':ax[5],'lim':(0,3),
						'cbLabel':r'KDP [°km$^{-1}$]','cmap':cmap,'ticks':[0,1,2,3],'x':dataLV1CEL.KDP.interpolate_na(dim='time',limit=200,method='nearest').time,'y':dataLV1CEL.height},
				}
				
				
	for i,rad in enumerate(radData.keys()):
		print(rad)
		#plot = radData[rad]['data'].plot(ax=radData[rad]['axis'],
		#			                   x='time',
		#			                   vmax=radData[rad]['lim'][1],
		#			                   vmin=radData[rad]['lim'][0],
		#			                   cmap=radData[rad]['cmap'],add_colorbar=False)#,shading='gouraud')#plot_rout.getNewNipySpectral(),add_colorbar=False)
		p1 = radData[rad]['axis'].pcolormesh(radData[rad]['x'],radData[rad]['y'],radData[rad]['data'].T,
												vmax=radData[rad]['lim'][1],
												vmin=radData[rad]['lim'][0],
												cmap=radData[rad]['cmap'])
		
		#v1 = np.linspace(radData[rad]['lim'][0], radData[rad]['lim'][1], 5, endpoint=True)
		#if alpha == 1:
		cb = plt.colorbar(p1,ax=radData[rad]['axis'],ticks=radData[rad]['ticks'],pad=0.001,aspect=15,extend='both')
		cb.set_label(radData[rad]['cbLabel'],fontsize=20)
		cb.ax.tick_params(labelsize=20)
		#else:
		#	cb = plt.colorbar(plot,ax=radData[rad]['axis'],ticks=radData[rad]['ticks'],pad=0.05,aspect=10,extend='both')
		#	cb.set_label(radData[rad]['cbLabel'],fontsize=20)
		#	cb.ax.tick_params(labelsize=18)
		#CS = Temp.temperature.plot.contour(ax=radData[rad]['axis'],y='range',levels=[-20,-10,0],colors='r',linewidths=[2,2,2],linestyles=['--','-.',':'])
		#manual_locations = [(pd.to_datetime('20220206 01:00:00'),7.5),(pd.to_datetime('20220206 01:00:00'),5),(pd.to_datetime('20220206 01:00:00'),1)]
		CS = radData[rad]['axis'].contour(Temp.time,Temp.range,Temp.temperature.T,(-20,-10),colors='k',linewidths=[2,2],linestyles=['-.','-.'])
		plt.clabel(CS, CS.levels, inline=True,fontsize=18,fmt='%1.f'+'°C')#,manual=True)
		#plt.clabel(CS, inline=1, fontsize=16,fmt='%1.f'+'°C',manual=manual_locations)
		if i == 0:
			radData[rad]['axis'].set_title(dateList[1].strftime('%Y%m%d'),fontsize=24)
		if rad == 'KDP':
			plt.setp(p1.axes.xaxis.get_majorticklabels(), rotation=0,horizontalalignment='center')
			radData[rad]['axis'].xaxis.set_major_formatter(mdates.DateFormatter("%H"))
			radData[rad]['axis'].set_xlabel('Hours [UTC]',fontsize=24)
		else:
			radData[rad]['axis'].tick_params(labelbottom=False)      
		#if rad == 'DWR_KaW':
		#	print(DWRKaW.time)
			
		#	x = 0
		#	y = 0
			#rect = patches.Rectangle((50, 100), 40, 30, linewidth=1, edgecolor='r', facecolor='none')
		radData[rad]['axis'].set_ylabel('')      
		#plt.setp(p1.axes.xaxis.get_majorticklabels(), rotation=0,horizontalalignment='center')
		#radData[rad]['axis'].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
		#radData[rad]['axis'].grid()
		#radData[rad]['axis'].set_xlabel('')  
		#for t in timesel:
		t = timesel[2]	
		radData[rad]['axis'].axvline(x=t,c='magenta',ls='--',lw=3)    
		#radData[rad]['axis'].axvline(x=timesel2,c='magenta',ls='--',lw=2)    
		radData[rad]['axis'].tick_params(axis='y',labelsize=22)
		radData[rad]['axis'].tick_params(axis='x',labelsize=22)      
		radData[rad]['axis'].set_ylim([0,10])
		radData[rad]['axis'].set_yticks([0,2,4,6,8,10])
		#radData[rad]['axis'].xaxis.set_minor_locator(MultipleLocator(4))
		#plt.locator_params(axis='x', nbins=12) 
		#radData[rad]['axis'].set_xticks(np.arange(0,13))
		hours = mdates.HourLocator(interval = 1)
		radData[rad]['axis'].xaxis.set_major_locator(hours)
		radData[rad]['axis'].xaxis.set_minor_locator(AutoMinorLocator())
		#radData[rad]['axis'].tick_params(which='both', width=2)
		radData[rad]['axis'].tick_params(which='major', length=7)
		radData[rad]['axis'].tick_params(which='minor', length=4)

		#plot.setlabel(radData[rad]['axis'],'('+string.ascii_lowercase[i]+')')
		#radData[rad]['axis'].text(pos0,8,'('+string.ascii_lowercase[i]+')',fontsize=24)

	fig.supylabel('Height above ground [km]',fontsize=24)
	#plt.tight_layout()
	filePathName = '{date}_moments_radiosonde_zoom_interp_turbo'.format(date=dateList[1].strftime('%Y%m%d'))
	print(filePathName)
	for a,let in zip(ax.flatten(),ascii_lowercase):
		plot.setlabel(a,'({})'.format(let),loc=1,borderpad=0.2,prop={'size':24})
		#a.set_xlim([pd.to_datetime('20220206 00:00:00'),pd.to_datetime('20220206 12:00:00')])
	#plt.tight_layout()
	#plt.show()
	#plt.savefig('/home/l/L.Terzi/Documents/Presentations/Meetings/PROM/PROM-workshop-2024-Leipzig/'+filePathName+'.png')#,bbox_inches='tight')#,dpi=300)
	plt.savefig('plots/'+filePathName+'.png')
	#plt.savefig('plots/'+filePathName+'.pdf')#,bbox_inches='tight',dpi=300)
	#plt.show()
	quit()

