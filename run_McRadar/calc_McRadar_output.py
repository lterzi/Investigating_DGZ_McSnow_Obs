#-*- coding: utf-8 -*-
# Licensed under a 3-clause BSD style license - see LICENSE.rst
# Author: Leonie von Terzi




import numpy as np
import mcradar as mcr
from mcradar import *
import matplotlib.pyplot as plt
import concurrent.futures
from time import time
def str2bool(v):
  return v.lower() in ("yes", "True", "t", "1","true")

def closest(lst, K):
    
     lst = np.asarray(lst)
     idx = (np.abs(lst - K)).argmin()
     return lst[idx]
def myround(x, base=5):
    return base * np.ceil(x/base)

#- get all variables necessary to calculate scattering from environment
convolute=True
elv = np.array([30,90])
freq = np.array([9.6e9,35.6e9,94.0e9]) # in Hz
ori_avg = True
beta = 0
beta_std = 10
selMode = 'KNeighborsRegressor'
n_neighbors = 10
scatMode = 'wobbling'
attenuation = False
lutPath = '/project/meteo/work/L.Terzi/McRadarTest/LUT/' #'/work/lvonterz/SSRGA/snowScatt/ssrga_LUT/' #'/data/optimice/McRadarLUTs/'
# define the velocity vector:
velVec = np.loadtxt('/project/meteo/work/L.Terzi/McSnow_depogrowth_paper/dopplerVelocities_Wband_CEL.txt')
#-- define range resolution 
heightRes = 36
outName = '9.6_35.5_94.0GHz_output_DDA_kdtree_with_habitcode_crystals_KDTree_new_30_90_oriavgTrue_beta0_beta_std0_convoluteTrue_attenuationFalse.nc'

allPaths = ['/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/NewAggsFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_10_mult1_frag1_Dmode75_timeend36000_nh14800_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag/',
            '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/NewAggsFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh13000_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag/',
            '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/NewAggsFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh14800_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag/',
            '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/NewAggsFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_10_mult1_frag1_Dmode75_timeend36000_nh13000_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag/',
            ]

for inputPath in allPaths:
    
    inputPath = 'data/' + inputPath
    print(inputPath)
    domTop = inputPath.split('domtop')[1].split('_')[0].split('.')[0]
    #domTop = 4000
    box_area = inputPath.split('ba')[1].split('_')[0]
    #box_area = 500
    box_area=float(box_area)/100

    mass2frname = 'mass2fr.nc' #'mass2fr.nc'

    print('loading the settings')
    

    #In order to avoid volume sampling problems, you have to insert the gridBaseArea as it was defined in the McSnow simulation
    dicSettings = mcr.loadSettings(dataPath=inputPath+mass2frname,velVec=velVec, #atmoFile=inputPath+'atmo.dat',
                                elv=elv, freq=freq,gridBaseArea=box_area,maxHeight=int(domTop),minHeight=0,
                                heightRes=heightRes,convolute=convolute,attenuation=attenuation,beta=beta,beta_std=beta_std,onlyIce=False,
                                scatSet={'mode':scatMode,'selmode':selMode,'n_neighbors':n_neighbors,'K2':0.93,'lutPath':lutPath,'orientational_avg':ori_avg})

    print('loading the McSnow output')
    #quit()
    # now generate a table from the McSnow output.
    mcTable = mcr.getMcSnowTable(dicSettings['dataPath'])
    mcTable = mcTable.where(~np.isnan(mcTable.vel),drop=True)

    # now determine the habit code: (listed at the top of the script)
    #habitcodes = [0,1,2,21,23,25,27,29,31,33,35,37,39,43,45,47]
    #ratioPD = myround((((mcTable.sNmono - mcTable['sp%pp'])/mcTable.sNmono).values)*10+40) #np.round(((mcTable.sNmono - mcTable['sp%pp'])/mcTable.sNmono).values,1)*10+40


    #print(mcTable['habit_code'].min().values, mcTable['habit_code'].max().values)

    #print('now here')
    if 'time' in mcTable:
        times = mcTable['time']
        selTime = mcTable['time'].max()
        mcTableTmp = mcTable.where(times==selTime,drop=True)	#mcTable[times==selTime]#
    else:
        mcTableTmp = mcTable
    #print('after sel')

    if dicSettings['onlyIce'] == True:
        coldT = dicSettings['temp'].where(dicSettings['temp'] < 273.15,drop=True)
        mcTableTmp = mcTableTmp.where((mcTableTmp['sHeight']>coldT.range.min().values) &
                                        (mcTableTmp['sHeight']<=coldT.range.max().values),drop=True)
    #print(mcTable.sMult.min().values, mcTable.sMult.max().values)
    #quit()
    print('getting things done :) -> calculating radar variables for '+str(freq)+'Hz')
    #output = mcr.fullRadarParallel(dicSettings, mcTableTmp)
    #print(output)
    output = mcr.fullRadar(dicSettings, mcTableTmp)
    #quit()
    #- calculate moments and noise from the spectra:	
    output['Ze_H'] = output['spec_H'].sum(dim='vel')
    output['Ze_V'] = output['spec_V'].sum(dim='vel')
    if 'spec_H_Agg' in output:
        output['Ze_H_Agg'] = output['spec_H_Agg'].sum(dim='vel')
        output['Ze_V_Agg'] = output['spec_V_Agg'].sum(dim='vel')
        output['ZDR_Agg'] = mcr.lin2db(output['Ze_H_Agg']/output['Ze_H_Agg'])

    if 'spec_H_Mono' in output:
        output['Ze_H_Mono'] = output['spec_H_Mono'].sum(dim='vel')
        output['Ze_V_Mono'] = output['spec_V_Mono'].sum(dim='vel')
        output['ZDR_Mono'] = mcr.lin2db(output['Ze_H_Mono']/output['Ze_H_Mono'])

    output['ZDR'] = mcr.lin2db(output['Ze_H']/output['Ze_H'])
    output['Ze_HV'] = output['spec_HV'].sum(dim='vel')
    output['LDR'] = mcr.lin2db(output['Ze_HV']/output['Ze_H'])
    output['MDV_H'] = (output['spec_H']*output['vel']).sum(dim='vel')/output['Ze_H']
    output['MDV_V'] = (output['spec_V']*output['vel']).sum(dim='vel')/output['Ze_V']
    #NoiseDens = dicSettings['noise_pow']/len(dicSettings['velCenterBin'])
    NoisePow = dicSettings['noise_pow']/(dicSettings['nfft']*dicSettings['velRes'])
    output['SNR_H'] = output['Ze_H']/NoisePow
    output['SNR_V'] = output['Ze_V']/NoisePow
    output['sSNR_H'] = output['spec_H']/dicSettings['noise_pow']
    output['sSNR_V'] = output['spec_V']/dicSettings['noise_pow']
            
    #-- now save it
    output.to_netcdf(inputPath+outName)#inputPath+outName)
    #singlePart.to_netcdf(inputPath+'test_singlescattering.nc')
