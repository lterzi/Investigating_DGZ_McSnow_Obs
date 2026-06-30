import xarray as xr
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import glob

def variableProfHist2dSimple(dwrHistDic, ta, variable, varTarget, xRange, xBins,contProf=False):
    
    if contProf==True:
        
        ta_2010 = ta.where((ta < -10) & (ta > -20))
        variable = get_cont_prof(variable,ta_2010)
        
    counts, varBins, taBinsProf = np.histogram2d(variable.values.flatten(),
                                                 ta.values.copy().flatten(),
                                                 range=[xRange,[-50, 0]], 
                                                 bins=[xBins, 100])
    dwrHistDic[varTarget]['hist'] = dwrHistDic[varTarget]['hist'] + counts
    
    return dwrHistDic, varBins, taBinsProf

def get_cont_prof(variable,ta,KDP=False):
  try:
    for i,t in enumerate(variable.time):
      ta_sel = ta.sel(time=t)  
      variable_sel = variable.sel(time=t)
      if KDP == True:
        variable_sel = variable_sel.where((variable_sel < 10.0) & (variable_sel > -10.0))
      ta_count = ta_sel.count(dim='range')
      variable_count = variable_sel.where(np.isfinite(ta_sel)).count(dim='range')
      variable_sel = variable_sel.where(ta_count==variable_count)
      #print(variable_sel)
      if i == 0:
        variable_tot = variable_sel
      else:
        variable_tot = xr.concat([variable_tot,variable_sel],dim='time')
  except:
    ta_count = ta.count(dim='range')
    variable_count = variable.where(np.isfinite(ta)).count(dim='range')
    variable_tot = variable.where(ta_count<=variable_count)  
  
  return variable_tot

def estPercentil(medFreq, cumFreq, centDwrBins):
    import scipy.interpolate as intp
    func = intp.interp1d(cumFreq, centDwrBins)
    intMedian = func(medFreq)
    
    return intMedian
def getPercentileLeonie(var,varBins,perc=0.5):
    '''
    calculate the percentile of the histogram
    INPUT:
    var: the dataarray of the variable to compute e.g. data['ZeHist']
    varBins: the name of the variable bins (e.g. 'Ze')
    perc: the percentile to calculate, default: 0.5 (median)
    RETURNS:
    med: percentile of histogram as xr.dataarray
    '''
    med = xr.DataArray(dims=['temperature'],coords={'temperature':var.temperature})
    med = med.rename(var.name)
    median_freq = (var.sum(dim=varBins) + 1)*perc
    cumsum = var.cumsum(dim=varBins)
    
    for t in var.temperature:
        try:
            med.loc[t] = estPercentil(median_freq.sel(temperature=t).values,cumsum.sel(temperature=t).values,var[varBins].values)
        except ValueError:
            med.loc[t] = np.nan
    return med
def plotMedian(ax,var,varBins,varName2plot,units,xlim=None,legend=False,ylabel=False,ylim=(0,-30),legendLoc='upper right',sEdges=False,calcmean=False):
    '''
    plot the classification into sZDRmax and KDP classes
    INPUT
    ax: ax object from plt.subplots()
    KDPbins: the KDP bins used for the classification, list or numpy array
    var: the name that the variable you want to plot has in the dataset (i.e. sZDRmaxHist). String
    varBins: the name of the bins in the dataset (i.e. sZDRmax). String
    varName2plot: the name you want your variable to have in the plot. String
    units: the units of the variable, this will be added to the x-axis
    xlim: limits of the x-axis. If None, then the max and min of the varBins are used
    legend: do you want to have a legend in your plot?
    ylabel: if False: no ylabel will be added to the plot
    ylim: the limits of the y-axis
    '''
    
    
    path='/project/meteo/work/L.Terzi/tripex_pol_scan/classifications/output/'
    #quit()
    #ls = ['-','--',':']
    if sEdges:
        data = xr.open_dataset('histogram_tripex_pol_scan.nc')
        ## getting the median profile from DWR-KaW 
        for i,var,varBins in zip(range(2),['minVelHist','maxVelHist'],['minVel','maxVel']):
            med = getPercentileLeonie(data[var],varBins)
            perc75 = getPercentileLeonie(data[var],varBins,perc=0.75)
            perc25 = getPercentileLeonie(data[var],varBins,perc=0.25)
            #if i == 1:
            #    #label='KDP '+str(kdp[0])+'...'+str(kdp[1])+r' °km$^{-1}$, N(Prof)='+str(data[var].attrs['numProfs'])
            #    if var2classify == 'KDP':
            #        label=var2classify+' '+str(kdp[0])+'...'+str(kdp[1])+r'°km$^{-1}$, N(Prof)='+str(data[var].attrs['numProfs'])
            #    elif var2classify == 'sZDRmax':
            #        label=var2classify+' '+str(kdp[0])+'...'+str(kdp[1])+r'dB, N(Prof)='+str(data[var].attrs['numProfs'])
            #    else:
            #        raise
            #else:
            label='_nolegend_'
            ax.plot(med, med.temperature, 
                    label = label, 
                    color='C0',linewidth=3)
            ax.fill_betweenx(perc75.temperature.values,perc25.values,perc75.values,
                        color='C0',ls='--',lw=2,alpha=0.2)
    else:
        
        data = xr.open_dataset('histogram_tripex_pol_scan.nc')
        ## getting the median profile
        med = getPercentileLeonie(data[var],varBins)
        perc75 = getPercentileLeonie(data[var],varBins,perc=0.75)
        perc25 = getPercentileLeonie(data[var],varBins,perc=0.25)
        if 'RH' in varBins:
            label = 'N(Profs)='+str(data[var].attrs['numProfs'])
        
        label='_nolegend'
        ax.plot(med, med.temperature, 
                label = label, 
                color='C0',linewidth=3)
        ax.fill_betweenx(perc75.temperature.values,perc25.values,perc75.values,
                        color='C0',ls='--',lw=2,alpha=0.2)
    ax.set_xlabel(varName2plot+' ['+units+']',fontsize=22)

    ax.grid(True,linestyle='-.')
    ax.axhline(y=-20,ls='--',color='r',linewidth=2)
    ax.axhline(y=-10,ls='--',color='r',linewidth=2)
    if 'RH' in varBins:
        ax.legend(loc=legendLoc,fontsize=15,bbox_to_anchor=(0., 0.72))#ncol=4,
    ax.set_ylim(ylim)
    if ylabel:
        ax.set_ylabel('Temperature [°C]',fontsize=22)
    if xlim:
        ax.set_xlim(xlim)
    else:
        ax.set_xlim(min(data[varBins]),max(data[varBins]))
    ax.tick_params(labelsize=18)
    #ax.text(pos[0],pos[1],label,fontsize=26)
    

    return ax#,lns
####################################################################################################################################################################

####################################################################################################################################################################
tripex_pol_scan_path = '/project/meteo/work/L.Terzi/tripex_pol_scan/output/'

dwrHistDic = {'dwrKaWHistProf':{'hist':0},
                'dwrXKaHistProf':{'hist':0},
                'dbzKaHistProf':{'hist':0},
                'mdvKaHistProf':{'hist':0},
                'zdrHistProf':{'hist':0},
                'kdpHistProf':{'hist':0},
                'sZDRmaxHistProf':{'hist':0},
                'maxVelHistProf':{'hist':0},
                'minVelHistProf':{'hist':0},
                'skewHistProf':{'hist':0},
			    }

files = sorted(glob.glob(tripex_pol_scan_path+'*/*/*/*All_mean.nc'))
for f in files:
    print(f)
    data = xr.open_dataset(f)
    xNBins = 120
    xRange = [-2.5, 1.5]
    if data.temperature.min() > 10:
        data['temperature'] = data.temperature - 273.15
    dwrHistDic, rvBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, data.MDV.sel(freq=35.5e9,method='nearest'), 'mdvKaHistProf', xRange, xNBins)

    # dwr_kaw
    xNBins = 110
    xRange = [-5,15]
    dwr_kaw = data.Ze.sel(freq=35.5e9,method='nearest')-data.Ze.sel(freq=94e9,method='nearest')
    dwrHistDic, dwrBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, dwr_kaw , 'dwrKaWHistProf', xRange, xNBins)

    # dwr_xka
    xNBins = 110
    xRange = [-5,15]
    dwr_xka = data.Ze.sel(freq=9.6e9,method='nearest')-data.Ze.sel(freq=35.5e9,method='nearest')
    dwrHistDic, dwrBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, dwr_xka, 'dwrXKaHistProf', xRange, xNBins)
    # dbz_ka
    xNBins = 110
    xRange = [-30,20]
    #data.Ze.sel(freq=35.5e9,method='nearest').plot(x='time',cmap='turbo')
    #plt.show()
    dwrHistDic, dbzBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, data.Ze.sel(freq=35.5e9,method='nearest'),  'dbzKaHistProf', xRange, xNBins)
    # dbz_ka
    xNBins = 110
    xRange = [-1,1]
    dwrHistDic, skewBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, data.SK.sel(freq=35.5e9,method='nearest'), 'skewHistProf', xRange, xNBins)                                                  
    # zdr
    xNBins = 110
    xRange = [-1,3]
    dwrHistDic, zdrBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, data.ZDR, 'zdrHistProf', xRange, xNBins)
    # kdp
    xNBins = 110
    xRange = [-1,4]
    dwrHistDic, kdpBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, data.KDP, 'kdpHistProf', xRange, xNBins)
    # sZDRmax
    xNBins = 110
    xRange = [-1,4]
    dwrHistDic, sZDRmaxBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, data.sZDRmax, 'sZDRmaxHistProf', xRange, xNBins) # TODO: what is going wrong here???

    # maxVel spectrum
    xNBins = 110
    xRange = [-2,2]
    dwrHistDic, maxVelBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, data.maxVel40dB, 'maxVelHistProf', xRange, xNBins)

    # minVel spectrum
    xNBins = 110
    xRange = [-3,1]
    dwrHistDic, minVelBins, taBins =  variableProfHist2dSimple(dwrHistDic, data.temperature, data.minVel40dB, 'minVelHistProf', xRange, xNBins)

dwrCenterBin = dwrBins[0:-1] + np.diff(dwrBins)/2.
taCenterBin = taBins[0:-1] + np.diff(taBins)/2.
skewCenterBin = skewBins[0:-1] + np.diff(skewBins)/2.
dbzCenterBin = dbzBins[0:-1] + np.diff(dbzBins)/2.
rvCenterBin = rvBins[0:-1] + np.diff(rvBins)/2.
kdpCenterBin = kdpBins[0:-1] + np.diff(kdpBins)/2.
zdrCenterBin = zdrBins[0:-1] + np.diff(zdrBins)/2.
sZDRmaxCenterBin = sZDRmaxBins[0:-1] + np.diff(sZDRmaxBins)/2.
maxVelCenterBin = maxVelBins[0:-1] + np.diff(maxVelBins)/2.
minVelCenterBin = minVelBins[0:-1] + np.diff(minVelBins)/2.

#--histogram variables
rvKaProfs = xr.DataArray(dwrHistDic['mdvKaHistProf']['hist'], 
                            coords={'temperature':taCenterBin,'MDV':rvCenterBin}, 
                            dims=('MDV','temperature'),
                            name='MDVHist')

dwrKaWProfs = xr.DataArray(dwrHistDic['dwrKaWHistProf']['hist'], 
                            coords={'temperature':taCenterBin,'DWR':dwrCenterBin}, 
                            dims=('DWR','temperature'),
                            name='DWRKaWHist')

dwrXKaProfs = xr.DataArray(dwrHistDic['dwrXKaHistProf']['hist'], 
                            coords={'temperature':taCenterBin,'DWR':dwrCenterBin}, 
                            dims=('DWR','temperature'),
                            name='DWRXKaHist')
dbzKaProfs = xr.DataArray(dwrHistDic['dbzKaHistProf']['hist'],
                            coords={'temperature':taCenterBin,'Ze':dbzCenterBin},
                            dims=('Ze','temperature'),
                            name='ZeHist')
skewProfs = xr.DataArray(dwrHistDic['skewHistProf']['hist'],
                            coords={'temperature':taCenterBin,'SK':skewCenterBin},
                            dims=('SK','temperature'),
                            name='SKHist')                           
kdpProfs = xr.DataArray(dwrHistDic['kdpHistProf']['hist'], 
                            coords={'temperature':taCenterBin,'KDP':kdpCenterBin}, 
                            dims=('KDP','temperature'),
                            name='KDPHist')
                    
zdrProfs = xr.DataArray(dwrHistDic['zdrHistProf']['hist'], 
                            coords={'temperature':taCenterBin,'ZDR':zdrCenterBin}, 
                            dims=('ZDR','temperature'),
                            name='ZDRHist')
sZDRmaxProfs = xr.DataArray(dwrHistDic['sZDRmaxHistProf']['hist'],
                            coords={'temperature':taCenterBin,'sZDRmax':sZDRmaxCenterBin},
                            dims=('sZDRmax','temperature'),
                            name='sZDRmaxHist')

maxVelProfs = xr.DataArray(dwrHistDic['maxVelHistProf']['hist'],
                            coords={'temperature':taCenterBin,'maxVel':maxVelCenterBin},
                            dims=('maxVel','temperature'),
                            name='maxVelHist')
minVelProfs = xr.DataArray(dwrHistDic['minVelHistProf']['hist'],
                            coords={'temperature':taCenterBin,'minVel':minVelCenterBin},
                            dims=('minVel','temperature'),
                            name='minVelHist')


## # saving as netCDF
dwrHist = xr.Dataset()
dwrHist = xr.merge([dwrHist, dwrKaWProfs, dwrXKaProfs, dbzKaProfs, rvKaProfs, zdrProfs, kdpProfs, sZDRmaxProfs, minVelProfs,maxVelProfs,skewProfs])
#dwrHist = xr.merge([dwrHist,dwrKaWProfs,peakProfs])
dwrHist.to_netcdf('histogram_tripex_pol_scan_tripex_pol.nc')


print(data)
#quit()


dwrHist = xr.open_dataset('histogram_tripex_pol_scan_tripex_pol.nc')
fig,ax = plt.subplots(nrows=3,ncols=3,figsize=(20,15),constrained_layout=True)
vars = list(dwrHist.keys())
print(dwrHist[vars[0]].coords)
for a,var in zip(ax.flatten(),vars):
    coords = list(dwrHist[var].coords.keys())
    p1 = a.pcolormesh(dwrHist[coords[1]],dwrHist.temperature,dwrHist[var].T,cmap='turbo')
    cbar = plt.colorbar(p1,ax=a)
    cbar.ax.tick_params(labelsize=16)
    cbar.set_label('Counts',fontsize=18)
    a.set_title(var.split('Hist')[0],fontsize=20)
    a.tick_params(labelsize=16)
    a.set_ylabel('Temperature [°C]',fontsize=18)
    a.set_ylim([0,-50])
plt.savefig('obs_stats_histograms.png')
plt.close()
print(dwrHist)

variables = {'ZeHist':{'varName2plot':'Ze','units':'dBz','varBins':'Ze','ylabel':False,'cbar':True,'lslegend':False,'legendLoc':'upper right','xlim':[-30,25]},#[-20,11]},#[-20,25]},
            'MDVHist':{'varName2plot':'MDV','units':r'ms$^{-1}$','varBins':'MDV','ylabel':False,'cbar':False,'lslegend':True,'legendLoc':'upper left','xlim':[-1.4,-0]},#[-1.2,-0.45]},#[-1.4,-0.5]},#
            'DWRKaWHist':{'varName2plot':r'DWR$_{\rm KaW}$','units':'dB','varBins':'DWR','ylabel':False,'cbar':False,'lslegend':True,'legendLoc':'upper right','xlim':[-0.5,6]},
               'DWRXKaHist':{'varName2plot':r'DWR$_{\rm XKa}$','units':'dB','varBins':'DWR','ylabel':False,'cbar':False,'lslegend':False,'legendLoc':'upper right','xlim':[-0.5,5]},
             'ZDRHist':{'varName2plot':'ZDR','units':'dB','varBins':'ZDR','ylabel':False,'cbar':False,'lslegend':False,'legendLoc':'upper right','xlim':[-0.1,1.3]},#[0.2,0.8]},#[-0.1,0.8]},#
               'sZDRmaxHist':{'varName2plot':r'sZDR$_{\rm max}$','units':'dB','varBins':'sZDRmax','ylabel':False,'cbar':False,'lslegend':True,'legendLoc':'upper right','xlim':[0.2,1.5]},
               'KDPHist':{'varName2plot':'KDP','units':r'°km$^{-1}$','varBins':'KDP','ylabel':False,'cbar':False,'lslegend':False,'legendLoc':'upper right','xlim':[-0.5,2.5]},
               'SKHist':{'varName2plot':'Skewness','units':r'','varBins':'SK','ylabel':False,'cbar':False,'lslegend':True,'legendLoc':'upper right','xlim':[-0.4,0.12]},
               'sEdgesHist':{'varName2plot':'sEdges','units':r'ms$^{-1}$','varBins':'sEdges','ylabel':False,'cbar':False,'lslegend':False,'legendLoc':'upper right','xlim':[-2.3,0.5]}}
             #'RHHist':{'varName2plot':'RH(water)','units':r'%','varBins':'RH','ylabel':True,'cbar':False,'lslegend':True,'legendLoc':'upper left','xlim':[60,100]},#[80,100]},
fig,axes = plt.subplots(ncols=3,nrows=3,figsize=(20,15),sharey=True)#,constrained_layout=True)
ax = axes.flatten()
for i,var in enumerate(variables):
    print(var)
    #print(vars[v]['varBins'])
    if 'sEdges' in var:
        plotMedian(ax[i],var,variables[var]['varBins'],
                variables[var]['varName2plot'],variables[var]['units'],legend=variables[var]['cbar'],ylabel=variables[var]['ylabel'],ylim=(0,-50),xlim=variables[var]['xlim'],legendLoc=variables[var]['legendLoc'],sEdges=True,calcmean=False)
    else:
        plotMedian(ax[i],var,variables[var]['varBins'], variables[var]['varName2plot'],variables[var]['units'],
                legend=variables[var]['cbar'],ylabel=variables[var]['ylabel'],ylim=(0,-50),xlim=variables[var]['xlim'],legendLoc=variables[var]['legendLoc'],calcmean=False)           
fig.supylabel('Temperature [°C] \n',fontsize=22)
lines,labels = ax[0].get_legend_handles_labels()
#lines, labels = [sum(lol, []) for lol in zip(*lines_labels)]
fig.legend(lines, labels,fontsize=16,loc='upper center')#,bbox_to_anchor=(0.5, 1.))
plt.tight_layout()
fig.subplots_adjust(top=0.955)
#plt.tight_layout()
#if len(KDPbins) == 2:
#    plt.savefig('plots/KDPclasses/All_kdpclasses_{}-{}_{}-{}_tripexPol_tripexPolScan.png'.format(KDPbins[0][0],KDPbins[0][1],KDPbins[1][0],KDPbins[1][1]))
#    plt.savefig('/home/l/L.Terzi/Documents/Presentations/Meetings/fragile_meetings/FRAGILE_meeting_LMU_2024/All_kdpclasses_{}-{}_{}-{}_tripexPol_tripexPolScan_nomean.png'.format(KDPbins[0][0],KDPbins[0][1],KDPbins[1][0],KDPbins[1][1]))
#elif len(KDPbins) == 3:
#    plt.savefig('plots/KDPclasses/All_kdpclasses_{}-{}_{}-{}_{}-{}_tripexPol_tripexPolScan_nomean.png'.format(KDPbins[0][0],KDPbins[0][1],KDPbins[1][0],KDPbins[1][1],KDPbins[2][0],KDPbins[2][1]))
#    plt.savefig('/home/l/L.Terzi/Documents/Presentations/Meetings/fragile_meetings/FRAGILE_meeting_LMU_2024/All_kdpclasses_{}-{}_{}-{}_{}-{}_tripexPol_tripexPolScan_nomean.png'.format(KDPbins[0][0],KDPbins[0][1],KDPbins[1][0],KDPbins[1][1],KDPbins[2][0],KDPbins[2][1]))
#else:
#    raise 
plt.savefig('median_profiles_statistics.png')
plt.show()
quit()