from scipy import constants
import pandas as pd
import xarray as xr
import numpy as np
import plotRoutines as plot
import matplotlib.pyplot as plt
from string import ascii_lowercase
import pickle

dataPath = '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/NewAggsFrag/'

#- plot concentrations
fig,ax = plt.subplots(ncols=3,figsize=(15,5),sharey=True,constrained_layout=True)
#- First row all Temperatures without fragmentation:
expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh14800_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag'
inputPath = dataPath+expID+'/'
atmoFile = np.loadtxt(inputPath+'atmo.dat')
mcTable = xr.open_dataset(inputPath+'mass2fr.nc') 
fontsize=20

'''
plot height profiles of superparticle number concentration. 
or of real particles
'''
gridBaseArea = 5
dz = 36
selTime = mcTable['time'].max()
times = mcTable['time']
mcTable = mcTable.where(times==selTime,drop=True)
mcTable = mcTable.sortby('sHeight').set_index(index='sHeight').rename({'index':'sHeight'})
height = atmoFile[:,0]
Temp = atmoFile[:,2] -273.15
atmoPD = pd.DataFrame(data=Temp,index=height,columns=['Temp'])
atmoPD.index.name='sHeight'
atmoXR = atmoPD.to_xarray()
atmoReindex = atmoXR.reindex_like(mcTable,method='nearest')
mcTable = xr.merge([atmoReindex,mcTable])

Heightrange = np.arange(0,9000,dz)
heightCenterBin = Heightrange[0:-1] + dz/2
#binheight,sheight = pd.cut(mcTable['sHeight'],bins=Heightrange,retbins=True)
#group according to velocity bins
mcTableMono = mcTable.where(mcTable['sNmono']==1)
mcTableAgg = mcTable.where(mcTable['sNmono']>1)
groupedMono = mcTableMono.groupby_bins('sHeight', Heightrange)
groupedAgg = mcTableAgg.groupby_bins('sHeight', Heightrange)
groupedTot = mcTable.groupby_bins('sHeight', Heightrange)
concMono = groupedMono.sum()['sMult']
concAgg = groupedAgg.sum()['sMult']
print((concAgg/(gridBaseArea*dz)).max())
concTot = groupedTot.sum()['sMult']
Temp = groupedTot.mean()['Temp']

ax[0].plot((concTot/(gridBaseArea*dz)).values,Temp.values,label='All',lw=2)
ax[0].plot((concAgg/(gridBaseArea*dz)).values,Temp.values,label='Aggregates',lw=2)
ax[0].plot((concMono/(gridBaseArea*dz)).values,Temp.values,label='Monomers',lw=2)
ax[0].set_xlabel('concentration per m$^{3}$',fontsize=fontsize)

ax[0].set_ylim(0,-50)
ax[0].set_title('Nucl. -20<-50°C, no frag.',fontsize=fontsize,y=1.05)
ax[0].set_ylabel('Temperature [°C]',fontsize=fontsize)
print('first concentration done')
ax[0].legend(fontsize=16)
#- Second row T<-20:
expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh13000_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag' #TODO change to 36000 timeend
inputPath = dataPath+expID+'/'
atmoFile = np.loadtxt(inputPath+'atmo.dat')
mcTable = xr.open_dataset(inputPath+'mass2fr.nc') 
gridBaseArea = 5
dz = 36
selTime = mcTable['time'].max()
times = mcTable['time']
mcTable = mcTable.where(times==selTime,drop=True)
mcTable = mcTable.sortby('sHeight').set_index(index='sHeight').rename({'index':'sHeight'})
height = atmoFile[:,0]
Temp = atmoFile[:,2] -273.15
atmoPD = pd.DataFrame(data=Temp,index=height,columns=['Temp'])
atmoPD.index.name='sHeight'
atmoXR = atmoPD.to_xarray()
atmoReindex = atmoXR.reindex_like(mcTable,method='nearest')
mcTable = xr.merge([atmoReindex,mcTable])

Heightrange = np.arange(0,9000,dz)
heightCenterBin = Heightrange[0:-1] + dz/2
mcTableMono = mcTable.where(mcTable['sNmono']==1)
mcTableAgg = mcTable.where(mcTable['sNmono']>1)
groupedMono = mcTableMono.groupby_bins('sHeight', Heightrange)
groupedAgg = mcTableAgg.groupby_bins('sHeight', Heightrange)
groupedTot = mcTable.groupby_bins('sHeight', Heightrange)
concMono = groupedMono.sum()['sMult']
concAgg = groupedAgg.sum()['sMult']
print((concAgg/(gridBaseArea*dz)).max())
concTot = groupedTot.sum()['sMult']
Temp = groupedTot.mean()['Temp']

ax[1].plot((concTot/(gridBaseArea*dz)).values,Temp.values,label='All',lw=2)
ax[1].plot((concAgg/(gridBaseArea*dz)).values,Temp.values,label='Aggregates',lw=2)
ax[1].plot((concMono/(gridBaseArea*dz)).values,Temp.values,label='Monomers',lw=2)
ax[1].set_xlabel('concentration per m$^{3}$',fontsize=fontsize)
ax[1].set_ylim(0,-50)
ax[1].set_title('Nucl. -10<-50°C, no frag.',fontsize=fontsize,y=1.05)
print('second concentration done')

#- Third row all T with fragmentation:
expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_10_mult1_frag1_Dmode75_timeend36000_nh14800_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag'
inputPath = dataPath+expID+'/'
atmoFile = np.loadtxt(inputPath+'atmo.dat')
mcTable = xr.open_dataset(inputPath+'mass2fr.nc') 
#ax = plot.plotConcOneRow(ax,mcTable,atmoFile,2,maxHeight=9000,ylim=[0,-50])
#ax[3,0].set_title('-10°C>T>-20°C',fontsize=fontsize,pad=30)
gridBaseArea = 5
dz = 36
selTime = mcTable['time'].max()
times = mcTable['time']
mcTable = mcTable.where(times==selTime,drop=True)
mcTable = mcTable.sortby('sHeight').set_index(index='sHeight').rename({'index':'sHeight'})
height = atmoFile[:,0]
Temp = atmoFile[:,2] -273.15
atmoPD = pd.DataFrame(data=Temp,index=height,columns=['Temp'])
atmoPD.index.name='sHeight'
atmoXR = atmoPD.to_xarray()
atmoReindex = atmoXR.reindex_like(mcTable,method='nearest')
mcTable = xr.merge([atmoReindex,mcTable])

Heightrange = np.arange(0,9000,dz)
heightCenterBin = Heightrange[0:-1] + dz/2
mcTableMono = mcTable.where(mcTable['sNmono']==1)
mcTableAgg = mcTable.where(mcTable['sNmono']>1)
groupedMono = mcTableMono.groupby_bins('sHeight', Heightrange)
groupedAgg = mcTableAgg.groupby_bins('sHeight', Heightrange)
groupedTot = mcTable.groupby_bins('sHeight', Heightrange)
concMono = groupedMono.sum()['sMult']
concAgg = groupedAgg.sum()['sMult']
print((concAgg/(gridBaseArea*dz)).max())
concTot = groupedTot.sum()['sMult']
Temp = groupedTot.mean()['Temp']

ax[2].plot((concTot/(gridBaseArea*dz)).values,Temp.values,label='All',lw=2)
ax[2].plot((concAgg/(gridBaseArea*dz)).values,Temp.values,label='Aggregates',lw=2)
ax[2].plot((concMono/(gridBaseArea*dz)).values,Temp.values,label='Monomers',lw=2)
ax[2].set_xlabel('concentration per m$^{3}$',fontsize=fontsize)
ax[2].set_ylim(0,-50)
ax[2].set_title('Nucl. -20<-50°C, with frag.',fontsize=fontsize,y=1.05)
print('third concentration done')

for a,let in zip(ax,ascii_lowercase):
    a.grid()
    a.tick_params(labelsize=18)
    #a.set_xlim([0,20000])
    a.set_yticks(-1*np.arange(0,50+1,10))
    plot.setlabel(a,'({})'.format(let),loc=2,prop={'size':24})

plt.savefig('20220206_042141_conc_stochAggs_fragmentation.png')
plt.savefig('20220206_042141_conc_stochAggs_fragmentation.pdf')
plt.close()
quit()


