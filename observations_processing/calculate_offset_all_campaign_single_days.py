# -*- coding: utf-8 -*-
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
import glob
from sys import argv
import matplotlib.dates as mdates

from raincoat.disdrometer.read_parsivel import readPars
from raincoat.FWD_sim import FWD_sim
#import raincoat.plot_func
import raincoat.disdrometer.pars_class as pc
from raincoat.radarFunctions import getVarTimeRange, getRadarVar
from raincoat.statistical_analysis.stat_anal_core import calculate_offset
def getclosestTemp(data,T):
	'''
	calculate range closest to a certain Temperature
	input:
	data: xr.dataset with temperature as variable and range as coordinate
	T: temperature to be selected in Kelvin
	returns: 
	closest range to the input temperature
	'''
	closestT = np.abs(T - data.temperature)
	#allna = closestT.isnull().all(dim='Vel')
	return data.range[closestT.argmin(dim='range')]
def flatten_List(matrix):
	flat_list = []
	for row in matrix:
		flat_list += row
	return flat_list


dates = pd.read_csv('days4calibration.txt',delimiter=' ')
dates = dates.drop(index=0)
#- band defined from outside (i.e. python3 calculate_offset_all_campaign_Davide.py Ka)
name,band,limit = argv
#- band: Ka or X
#- limit: limit of max Ze (Ka:20, X:30)
# Definitions and Functions
pars_class, bin_edges = pc.pars_class()
# Create a list of parsivel and radar data
pathData = '/archive/meteo/external-obs/juelich/' #'/scratch/l/L.Terzi/campaign_aux_data/'
#pathPro = pathData+'campaign_aux_data/tripex-pol-scan/wband_scan/processed/' # this contains the regridded and dealized spectra
pathRes = pathData + 'campaign_aux_data/tripex-pol-scan/wband_scan/resampled/'
pathDisdro = pathData + 'parsivel/'

#band = 'Ka'

# path of rain scattering tables
filepath_rainscat = '/project/meteo/work/L.Terzi/raincoat/samplefiles/scattering/'

if band == 'X':
	joyrad = 'joyrad10'
	filename = filepath_rainscat + '273.15_9.6GHz.csv'#
	height_bot = 400
	height_top = 440
	pathJoyrad = pathData + 'campaign_aux_data/tripex-pol/{}/resampled/'.format(joyrad)

elif band == 'Ka':
	joyrad = 'joyrad35'
	filename = filepath_rainscat + '273.15_35.6GHz.csv'#
	height_bot = 400
	height_top = 440
	pathJoyrad = pathData + 'campaign_aux_data/tripex-pol/{}/resampled/'.format(joyrad)

else:
	joyrad = ''
	filename = filepath_rainscat + '283.15_94.0GHz.csv'#
	dates = dates[0:-1]
	height_bot = 150
	height_top = 180

offset_dic_all = {'mid_time':[],'offset_calc_median':[],'offset_calc_overlap':[],'offset_calc_cumulative_dist':[]}
print(offset_dic_all)
#fig,ax = plt.subplots(ncols=len(dates),figsize=(15,5),constrained_layout=True)
mosaic = """
AAABBBCCC
.DDDEEE..
"""
fig, ax = plt.subplot_mosaic(mosaic, figsize=(15, 10), constrained_layout=True)
#fig,ax = plt.subplots(ncols=2,nrows=3,figsize=(10,15),constrained_layout=True)
for (label,a),tstart,tend in zip(ax.items(),dates.dateStart.values,dates.dateEnd.values):
	tstart = pd.to_datetime(tstart,format='%Y%m%d_%H%M'); tend = pd.to_datetime(tend,format='%Y%m%d_%H%M')
	print(tstart,tend)
	average_delta = (tend - tstart) / 2
	mid_time = tstart + average_delta
	#if i == 0:
	if tstart.strftime('%Y%m%d') == tend.strftime('%Y%m%d'):
		if band in 'XKa':
			radarfiles = sorted(glob.glob('{path}{date}_mon_{joyrad}.nc'.format(path=pathJoyrad,date=tstart.strftime('%Y%m%d'),joyrad=joyrad)))
		else:
			radarfiles = sorted(glob.glob('{path}{date}_ZEN_moments_wband_scan.nc'.format(path=pathRes,date=tstart.strftime('%Y%m%d'))))
		
		disdrofiles = glob.glob('{path}{year}/{month}/{day}/sups_joy_dm00_l1_any_v00_{date}.nc'.format(path=pathDisdro,year=tstart.strftime('%Y'),
																			month = tstart.strftime('%m'),
																			day = tstart.strftime('%d'),
																			date = tstart.strftime('%Y%m%d')))
	else:
		if band in 'XKa':
			radarfiles = ['{path}{date}_mon_{joyrad}.nc'.format(path=pathJoyrad,date = d.strftime('%Y%m%d'),joyrad=joyrad) for d in [tstart,tend]] 
		else:
			radarfiles = ['{path}{date}_ZEN_moments_wband_scan.nc'.format(path=pathRes,date = d.strftime('%Y%m%d')) for d in [tstart,tend]] 
		disdrofiles = sorted(flatten_List([glob.glob('{path}{year}/{month}/{day}/sups_joy_dm00_l1_any_v00_{date}.nc'.format(path=pathDisdro,year=tstart.strftime('%Y'),
																				month = tstart.strftime('%m'),
																				day = d.strftime('%d'),
																				date = d.strftime('%Y%m%d'))) for d in [tstart,tend]]))
	
	print(disdrofiles)
	disdroList = [readPars(i,var_dmean='N') for i in disdrofiles]
	pDF = pd.concat([i[0] for i in disdroList]).sort_index() # Ze, time and rain rate
	nDF = pd.concat([i[1] for i in disdroList]).sort_index() # log10(d mean)
	vDF = pd.concat([i[2] for i in disdroList]).sort_index() # mean v
	
	pDF = pDF[pDF['rainrate'] > 0.1]
	nDF = nDF.loc[pDF.index]
	vDF = vDF.loc[pDF.index]
	
	fwd_DFall = FWD_sim(filename, pDF.index, nDF.values.T, bin_edges)
	if band in 'XKa':
		radarVar = 'Zg'
	else: 
		radarVar = 'Ze'
	radarList = [getVarTimeRange(getRadarVar(i, '2001.01.01. 00:00:00', radarVar), height_bot, height_top, tstart, tend) for i in radarfiles]
	radarData = xr.concat(radarList, 'time')
	print(radarData)
	fwd_DF = fwd_DFall[tstart:tend]
	radarData = radarData.reindex({'time':fwd_DF.index},method='nearest',tolerance='2T')
	
	radarData = radarData.where(radarData < float(limit))
	fwd_DF['radar'] = radarData.values
	fwd_DF = fwd_DF.where(~np.isnan(fwd_DF.radar),np.nan)
	
	radarFlat = radarData.values.flatten()
	radarFlat = radarFlat[~np.isnan(radarFlat)]
	
	#print(len(radarFlat))
	offset_dic = calculate_offset(radarFlat, fwd_DF['Ze_tmm'] - fwd_DF['A']*0.0005*(height_top+height_bot),
				              method='all', binsize=50, range_val=[-40, 40], shiftrange=20, shiftstep=0.1)
	#print(offset_dic)
	offset_dic_all['mid_time'].append(mid_time)
	offset_dic_all['offset_calc_median'].append(offset_dic['offset_calc_median'])
	offset_dic_all['offset_calc_overlap'].append(offset_dic['offset_calc_overlap'])
	offset_dic_all['offset_calc_cumulative_dist'].append(offset_dic['offset_calc_cumulative_dist'])
	
	# plot histograms:
	n_rad, bins_rad, patches_rad = a.hist(radarFlat, range=[-40, 40], bins=50, density=True,
						        label='Radar, offset:{:.2f}'.format(offset_dic["offset_calc_median"]), alpha=0.5)
	n_pars, bins_pars, patches_pars = a.hist(fwd_DF['Ze_tmm'] - fwd_DF['A']*0.0005*(height_top+height_bot), range=[-40, 40], bins=50, density=True,label='Parsivel',alpha=0.5)
	median_distradar = np.nanmedian(radarFlat)
	median_distpars = np.nanmedian(fwd_DF['Ze_tmm'] - fwd_DF['A']*0.0005*(height_top+height_bot))
	a.axvline(x=median_distradar, color='C0', linestyle='dashed', linewidth=2,label='median Radar: {:.2f}'.format(median_distradar))
	a.axvline(x=median_distpars, color='C1', linestyle='dashed', linewidth=2,label='median Parsivel: {:.2f}'.format(median_distpars))

	a.legend(fontsize=13,loc='upper left')
	a.tick_params(labelsize=18)
	a.set_xlabel('Ze [dB]',fontsize=20)
	a.set_xlim([0,30])
	a.set_ylabel('Density',fontsize=20)
	ymin, ymax = a.get_ylim()
	a.set_ylim(ymin, ymax * 1.4)
	if tstart.strftime('%Y%m%d') == tend.strftime('%Y%m%d'):
		a.set_title('{}'.format(tstart.strftime('%Y%m%d')),fontsize=18)
	else:
		a.set_title('{}-{}'.format(tstart.strftime('%Y%m%d'),tend.strftime('%Y%m%d')),fontsize=18)
plt.savefig('Ze_histograms_{band}-band_all_days.png'.format(band=band))
plt.savefig('Ze_histograms_{band}-band_all_days.pdf'.format(band=band))
	
	
