from scipy import constants
import pandas as pd
import xarray as xr
import numpy as np
import plotRoutines as plot
import matplotlib.pyplot as plt
from string import ascii_lowercase

dataPath = '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/NewAggsFrag/'
#-- define colormaps
cmap = 'turbo'
# with habit prediction, with and without fragmentation
fig,ax = plt.subplots(nrows=4,ncols=6,figsize=(27,22),sharey=True)#(25,25/6*5) #,constrained_layout=True
#- First row obseravtions:
plot.plotOneRowObs('20220206 04:21:41',ax,0,ylim=[0,-50],xlabel1=True,cmap=cmap)
#ax[0,2].set_title('Observations',fontsize=26,x=1.25,y=1.1)
for a,let in zip(ax[0,:],ascii_lowercase):
    plot.setlabel(a,'(I{})'.format(let),loc=2,prop={'size':24})

# second row: only cold temperatures without fragmentation
expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh14800_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag'
inputPath = dataPath+expID+'/'
output = xr.open_dataset(inputPath+'9.6_35.5_94.0GHz_output_wobbling_KNeighborsRegressor_n_neigh10_habitcode_30_90_oriavgTrue_beta0_beta_std20_convoluteTrue_attenuationFalse_Nmono1.nc')
output['Ze_H_Agg'] = output['spec_H_Agg'].sum(dim='vel')
output['Ze_V_Agg'] = output['spec_V_Agg'].sum(dim='vel')
output['Ze_H_Mono'] = output['spec_H_Mono'].sum(dim='vel')
output['Ze_V_Mono'] = output['spec_V_Mono'].sum(dim='vel')
output['ZDR_Agg'] = 10*np.log10(output['Ze_H_Agg']/output['Ze_V_Agg'])
output['ZDR_Mono'] = 10*np.log10(output['Ze_H_Mono']/output['Ze_V_Mono'])
output['ZDR'] = 10*np.log10(output['Ze_H']/output['Ze_V'])
atmoFile = np.loadtxt(inputPath+'atmo.dat')
plot.plotOneRow(ax,output,atmoFile,1,ylim=[0,-50],cmap=cmap,legend=True)#ylabel=True,
for a,let in zip(ax[1,:],ascii_lowercase):
    plot.setlabel(a,'(II{})'.format(let),loc=2,prop={'size':24})

# Third row all temperatures without fragmentation:
expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh13000_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag' #TODO change to 36000 timeend
inputPath = dataPath+expID+'/'
output = xr.open_dataset(inputPath+'9.6_35.5_94.0GHz_output_wobbling_KNeighborsRegressor_n_neigh10_habitcode_30_90_oriavgTrue_beta0_beta_std20_convoluteTrue_attenuationFalse_Nmono1.nc')
output['Ze_H_Agg'] = output['spec_H_Agg'].sum(dim='vel')
output['Ze_V_Agg'] = output['spec_V_Agg'].sum(dim='vel')
output['Ze_H_Mono'] = output['spec_H_Mono'].sum(dim='vel')
output['Ze_V_Mono'] = output['spec_V_Mono'].sum(dim='vel')
output['ZDR_Agg'] = 10*np.log10(output['Ze_H_Agg']/output['Ze_V_Agg'])
output['ZDR_Mono'] = 10*np.log10(output['Ze_H_Mono']/output['Ze_V_Mono'])
output['ZDR'] = 10*np.log10(output['Ze_H']/output['Ze_V'])
atmoFile = np.loadtxt(inputPath+'atmo.dat')
plot.plotOneRow(ax,output,atmoFile,2,ylim=[0,-50],cmap=cmap)
for a,let in zip(ax[2,:],ascii_lowercase):
    plot.setlabel(a,'(III{})'.format(let),loc=2,prop={'size':24})

# fourth row_ all temperatures with fragmentation
expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_10_mult1_frag1_Dmode75_timeend36000_nh14800_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag'
inputPath = dataPath+expID+'/'
output = xr.open_dataset(inputPath+'9.6_35.5_94.0GHz_output_wobbling_KNeighborsRegressor_n_neigh10_habitcode_30_90_oriavgTrue_beta0_beta_std20_convoluteTrue_attenuationFalse_Nmono1.nc')
output['Ze_H_Agg'] = output['spec_H_Agg'].sum(dim='vel')
output['Ze_V_Agg'] = output['spec_V_Agg'].sum(dim='vel')
output['Ze_H_Mono'] = output['spec_H_Mono'].sum(dim='vel')
output['Ze_V_Mono'] = output['spec_V_Mono'].sum(dim='vel')
output['ZDR_Agg'] = 10*np.log10(output['Ze_H_Agg']/output['Ze_V_Agg'])
output['ZDR_Mono'] = 10*np.log10(output['Ze_H_Mono']/output['Ze_V_Mono'])
output['ZDR'] = 10*np.log10(output['Ze_H']/output['Ze_V'])
atmoFile = np.loadtxt(inputPath+'atmo.dat')
plot.plotOneRow(ax,output,atmoFile,3,ylim=[0,-50],cmap=cmap,xlabel=True)
for a,let in zip(ax[3,:],ascii_lowercase):
    plot.setlabel(a,'(IV{})'.format(let),loc=2,prop={'size':24})

#plt.tight_layout()
plt.figtext(0.5,0.98, "Observations", ha="center", va="top", fontsize=35)
plt.figtext(0.5,0.74, 'Nucl. -20<-50°C, no fragmentation', ha="center", va="top", fontsize=35)
plt.figtext(0.5,0.5, 'Nucl. -10<-50°C, no fragmentation', ha="center", va="top", fontsize=35)
plt.figtext(0.5,0.255, 'Nucl. -10<-50°C, with fragmentation', ha="center", va="top", fontsize=35)
fig.supylabel('Temperature [°C]',fontsize=35)
plt.subplots_adjust(left=0.075, right=0.96, 
                    top=0.95, bottom=0.05, 
                    wspace=0.3, hspace=0.4)
plt.savefig('20220206_McSnow_forwardsim_fragmentation_turbo.png')
#plt.savefig('/home/l/L.Terzi/Documents/Presentations/Meetings/fragile_meetings/Fragile_meeting_DWD_2024/20220206_McSnow_forwardsim_fragmentation.png')
plt.close()
    #quit()

