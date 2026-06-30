'''
This is the beginning of plotting routines for McSnow output
'''
import matplotlib.pyplot as plt
import xarray as xr
import pandas as pd
#import mcradar as mcr
import numpy as np
from matplotlib import cm
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
import matplotlib.colors as colors
import matplotlib as mpl
from scipy import constants
import warnings
from matplotlib.ticker import FormatStrFormatter
from string import ascii_lowercase
from matplotlib.lines import Line2D
warnings.filterwarnings('ignore')

def setlabel(ax, label, loc=2, borderpad=0.6, **kwargs):
    legend = ax.get_legend()
    if legend:
        ax.add_artist(legend)
    line, = ax.plot(np.nan,np.nan,color='none',label=label)
    label_legend = ax.legend(handles=[line],loc=loc,handlelength=0,handleheight=0,handletextpad=0,borderaxespad=0,borderpad=borderpad,frameon=False,**kwargs)
    label_legend.remove()
    ax.add_artist(label_legend)
    line.remove()
    return ax
#import math
def lin2db(data):
	return 10*np.log10(data)
def db2lin(data):
	return 10**(data/10)

def plotOneRow(ax,output,atmoFile,i,plotEdges=False,ylim=None,largeKDP=False,legend=False,largeDWR=False,xlabel=False,xlabel1=False,ylabel=False,cmap='turbo',plotZDRsplit=False,plotTemp=True,move2zero=True,shade=False):
	height = atmoFile[:,0]
	Temp = atmoFile[:,2] -273.15
	atmoPD = pd.DataFrame(data=Temp,index=height,columns=['Temp'])
	atmoPD.index.name='range'
	atmoXR = atmoPD.to_xarray()
	atmoReindex = atmoXR.reindex_like(output,method='nearest')
	output = xr.merge([atmoReindex,output])
	output['range'] = output['range']/1e3
	
	specH90 = lin2db(output['spec_H'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)) # Ka-Band reflectivity
	specH90W = lin2db(output['spec_H'].sel(wavelength=3,elevation=90,method='nearest',tolerance=2)) # Ka-Band reflectivity
	if 'spec_H1' in output:
		specH30 = lin2db(output['spec_H1'].sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2))
	else:
		specH30 = lin2db(output['spec_H'].sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2))
	specV30 = lin2db(output['spec_V'].sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2))
#	
	specH90 = specH90.where(specH90 > -60)
	specH90W = specH90W.where(specH90W > -60)
	specH30 = specH30.where(specH30 > -60)
	specV30 = specV30.where(specV30 > -60)
	sZDR = specH30- specV30
	ZeH = lin2db(db2lin(specH30).sum(dim='vel'))
	ZeV = lin2db(db2lin(specV30).sum(dim='vel'))
	ZDR = ZeH - ZeV#lin2db(10**(output.spec_H.sum(dim='vel')/10)/10**(output.spec_V.sum(dim='vel')/10))
	
	specH90 = specH90.where(lin2db(output.sSNR_H.sel(wavelength=8.4,elevation=90,method='nearest'))>1)
	sZDR = sZDR.where(lin2db(output.sSNR_H.sel(wavelength=3.189,elevation=30,method='nearest'))>10)
	sZDR = sZDR.where(lin2db(output.sSNR_V.sel(wavelength=3.189,elevation=30,method='nearest'))>10)
	ZDR = ZDR.where(lin2db(output.SNR_H.sel(wavelength=3.189,elevation=30,method='nearest'))>10)
	ZDR = ZDR.where(lin2db(output.SNR_V.sel(wavelength=3.189,elevation=30,method='nearest'))>10)
	KDP = output.KDP.where(lin2db(output.SNR_H.sel(wavelength=3.189,elevation=30,method='nearest'))>10)
	KDP = output.KDP.where(lin2db(output.SNR_V.sel(wavelength=3.189,elevation=30,method='nearest'))>10)
     

	if plotTemp:
		ycoord = 'Temp'
		ylbl='Temperature [°C]'
	else:
		ycoord = 'range'
		ylbl='Height [km]'

	if 'Ze_H_Agg' in output:
		if shade:
			ax[i,0].plot(lin2db(output['Ze_H'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)),output[ycoord],lw=2,c='C0',label='Ze',alpha=0.2)
			lns1=ax[i,0].plot(lin2db(output['Ze_H'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)).where(output.Temp<-8),output[ycoord],lw=2,c='C0',label='Ze')
			ax[i,0].plot(lin2db(output['Ze_H_Agg'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)),output[ycoord],lw=2,c='C0',ls='-.',alpha=0.2)
			ax[i,0].plot(lin2db(output['Ze_H_Mono'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)),output[ycoord],lw=2,c='C0',ls=':',alpha=0.2)
			lns2=ax[i,0].plot(lin2db(output['Ze_H_Agg'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)).where(output.Temp<-8),output[ycoord],lw=2,c='C0',ls='-.',label=r'Ze$_{\rm Agg}$')
			lns3=ax[i,0].plot(lin2db(output['Ze_H_Mono'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)).where(output.Temp<-8),output[ycoord],lw=2,c='C0',ls=':',label=r'Ze$_{\rm Mono}$')
		else:
			lns1=ax[i,0].plot(lin2db(output['Ze_H'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)),output[ycoord],lw=2,c='C0',label='Ze')
			lns2=ax[i,0].plot(lin2db(output['Ze_H_Agg'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)),output[ycoord],lw=2,c='C0',ls='-.',label=r'Ze$_{\rm Agg}$')
			lns3=ax[i,0].plot(lin2db(output['Ze_H_Mono'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)),output[ycoord],lw=2,c='C0',ls=':',label=r'Ze$_{\rm Mono}$')
		    
		lns1 = lns1+lns2+lns3
	else:
		lns1=ax[i,0].plot(lin2db(output['Ze_H'].sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)),output[ycoord],lw=2,label='Ze')
	if xlabel:
		ax[i,0].set_xlabel('Ze [dBz]',fontsize=28)
	# if not ylim:
	# 	if ycoord=='Temp':
	# 		ax[i,0].set_ylim([0,np.min(output[ycoord])-1])	
	# 	else:
	# 		ax[i,0].set_ylim([0,np.max(output[ycoord])])	
	#ax[i,0].set_xlim([-50,25])
	ax[i,0].set_xlim([-40,25])
	ax[i,0].set_xticks([-40,-20,0,20])
	
	if ylabel:
		ax[i,0].set_ylabel(ylbl,fontsize=28)
	ax1 = ax[i,0].twiny()
	if shade:
		ax1.plot(output.MDV_H.sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2),output[ycoord],lw=2,color='C1',label='MDV',alpha=0.2)
		lns2=ax1.plot(output.MDV_H.sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2).where(output.Temp<-8),output[ycoord],lw=2,color='C1',label='MDV')
		
		ax1.plot(output.MDV_Agg.sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2),output[ycoord],lw=2,color='C1',label='MDV',alpha=0.2)
		lns3=ax1.plot(output.MDV_Agg.sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2).where(output.Temp<-8),output[ycoord],lw=2,color='C1',ls='-.',label=r'MDV$_{\rm Agg}$')
		
		ax1.plot(output.MDV_Mono.sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2),output[ycoord],lw=2,color='C1',label='MDV',alpha=0.2)
		lns4=ax1.plot(output.MDV_Mono.sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2).where(output.Temp<-8),output[ycoord],lw=2,color='C1',ls=':',label=r'MDV$_{\rm Mono}$')
		lns2 = lns2+lns3+lns4
		
		ax[i,0].fill_between([-40,25],[-8,-8],color='grey',alpha=0.2)
    
	else:
		lns2=ax1.plot(output.MDV_H.sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2),output[ycoord],lw=2,color='C1',label='MDV')
	if xlabel1:
		ax1.set_xlabel(r'MDV [ms$^{-1}$]',fontsize=28,color='C1')
	ax1.tick_params(axis='both', which='major', labelsize=24,labelcolor='C1',color='C1')
	ax1.set_xlim([-4/3,0])
	ax1.set_xticks([-4/3,-1,-2/3,-1/3,0])
	#ax1.set_xlim([-2,0])
	#ax1.set_xticks([-2,-1,0])
	ax1.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
	ax1.tick_params(labelsize=24)
	# if legend:
	# 	lns = lns1 + lns2
	# 	labs = [l.get_label() for l in lns]
	# 	ax[i,0].legend(lns, labs,fontsize=18,loc='lower center',ncol=2)
	if legend:
		legend_handles = [
		Line2D([0], [0], color='C0', lw=2, ls='-', label='Ze'),
		Line2D([0], [0], color='C1', lw=2, ls='-', label='MDV'),
		Line2D([0], [0], color='grey', lw=2, ls='-.', label='Agg'),
		Line2D([0], [0], color='grey', lw=2, ls=':', label='Mono'),
		]
		ax[i,0].legend(
					handles=legend_handles,
					fontsize=18,
					loc='center right',
					#ncol=2,
					#columnspacing=0.6
					)
	#ax[0].legend(fontsize=15,ncol=4,bbox_to_anchor=(0,1,1.,0))
	  
	DWRKaW = lin2db(output['Ze_H'].where(lin2db(output.SNR_H)>10).sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2)) - lin2db(output['Ze_H'].where(lin2db(output.SNR_H)>10).sel(wavelength=3.189,elevation=90,method='nearest',tolerance=2))
	DWRKaW = DWRKaW.rolling(range=2).mean()
	Temp_dwr = output['Temp'].rolling(range=2).mean()
	if shade:
		ax[i,1].plot(DWRKaW,output[ycoord],lw=2,c='C0',alpha=0.2)
		ax[i,1].plot(DWRKaW.where(Temp_dwr<-8),output[ycoord],lw=2,c='C0',label='DWR$_{KaW}$')
	else:
		ax[i,1].plot(DWRKaW,output[ycoord],lw=2,c='C0',label='DWR$_{KaW}$')
	#DWRKaW = lin2db(output['Ze_H'].where(lin2db(output.SNR_H)>10).sel(wavelength=8.44,elevation=30,method='nearest',tolerance=2)) - lin2db(output['Ze_H'].where(lin2db(output.SNR_H)>10).sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2))
	#ax[i,1].plot(DWRKaW,output['Temp'],lw=2,c='C0',ls=':',label='30° elv')
	
	DWRXKa = lin2db(output['Ze_H'].where(lin2db(output.SNR_H)>10).sel(wavelength=31.23,elevation=90,method='nearest',tolerance=2)) - lin2db(output['Ze_H'].where(lin2db(output.SNR_H)>10).sel(wavelength=8.44,elevation=90,method='nearest',tolerance=2))
	DWRXKa = DWRXKa.rolling(range=2).mean()
	if shade:
		ax[i,1].plot(DWRXKa,output[ycoord],lw=2,c='C1',alpha=0.2)
		ax[i,1].plot(DWRXKa.where(Temp_dwr<-8),output[ycoord],lw=2,c='C1',label='DWR$_{XKa}$')#
		ax[i,1].fill_between([-0.1,8],[-8,-8],color='grey',alpha=0.2)
	
	else:
		ax[i,1].plot(DWRXKa,output[ycoord],lw=2,c='C1',label='DWR$_{XKa}$')
	#DWRXKa = lin2db(output['Ze_H'].where(lin2db(output.SNR_H)>10).sel(wavelength=31.23,elevation=30,method='nearest',tolerance=2)) - lin2db(output['Ze_H'].where(lin2db(output.SNR_H)>10).sel(wavelength=8.44,elevation=30,method='nearest',tolerance=2))
	#ax[i,1].plot(DWRXKa,output['Temp'],lw=2,c='C1',ls=':')
	if xlabel:
		ax[i,1].set_xlabel('DWR [dB]',fontsize=28)
	if legend:
		ax[i,1].legend(fontsize=18,loc='upper right')
	ax[i,1].set_xlim([-0.1,8])
	ax[i,1].set_xticks([0,2,4,6,8])
	#ax[i,1].set_xlim([-0.2,15])
	#ax[i,1].set_xticks([0,5,10,15])
	sDWRKaW = specH90-specH90W
	#sDWRKaW1 = specH901-specH901W
	
	if shade:
		ax[i,2].pcolormesh(output.vel,output[ycoord],specH90,vmin=-40,vmax=10,cmap=cmap,shading='auto',alpha=0.2)
		p1=ax[i,2].pcolormesh(output.vel,output[ycoord],specH90.where(output.Temp<-8),vmin=-40,vmax=10,cmap=cmap,shading='auto')
		ax[i,2].fill_between([-2,0.5],[-8,-8],color='grey',alpha=0.2)

	else:
		p1=ax[i,2].pcolormesh(output.vel,output[ycoord],specH90,vmin=-40,vmax=10,cmap=cmap,shading='auto')
	#p1=ax[i,2].pcolormesh(output.vel,output[ycoord],sDWRKaW,vmin=-2,vmax=15,cmap=cmap,shading='auto')
	if ('minVel40dB' in output) and (plotEdges==True):
		ax[i,2].plot(output.minVel40dB.sel(wavelength=8.44,method='nearest',tolerance=2),output[ycoord],lw=2,c='r')
		ax[i,2].plot(output.maxVel40dB.sel(wavelength=8.44,method='nearest',tolerance=2),output[ycoord],lw=2,c='r')
	cb = plt.colorbar(p1,ax=ax[i,2],extend='both')
	cb.set_label('sZe [dBz]',fontsize=26)
	#cb.set_label('sDRWKaW [dB]',fontsize=26)
	#cb.set_ticks([-30,-20,-10,0,10])
	cb.ax.tick_params(labelsize=24)
	if xlabel:
		ax[i,2].set_xlabel(r'v$_{\rm Doppler}$ [ms$^{-1}$]',fontsize=32)
#	ax[i,2].set_xlim([-2,0.5])
#	ax[i,2].set_xticks([-2,-1,0])
	#ax[i,2].set_xlim([-2.5,0])
	ax[i,2].set_xlim([-2,0.5])
	ax[i,2].set_xticks([-2,-1,0])
	
	if 'KDPAgg' in output: 
		if shade:
			ax[i,3].plot(KDP.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,c='C0',alpha=0.2)
			ax[i,3].plot(KDP.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2).where(output.Temp<-8),output[ycoord],c='C0',lw=2,label='KDP')
			ax[i,3].plot(output.KDPAgg.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,c='C0',ls='-.',alpha=0.2)
			ax[i,3].plot(output.KDPMono.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,ls=':',c='C0',alpha=0.2)
			ax[i,3].plot(output.KDPAgg.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2).where(output.Temp<-8),output[ycoord],lw=2,c='C0',ls='-.',label=r'KDP$_{\rm Agg}$')
			ax[i,3].plot(output.KDPMono.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2).where(output.Temp<-8),output[ycoord],lw=2,ls=':',c='C0',label=r'KDP$_{\rm Mono}$')
			ax[i,3].fill_between([0,3.2],[-8,-8],color='grey',alpha=0.2)
	
		else:
			ax[i,3].plot(KDP.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],c='C0',lw=2,label='KDP')
			ax[i,3].plot(output.KDPAgg.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,c='C0',ls='-.',label=r'KDP$_{\rm Agg}$')
			ax[i,3].plot(output.KDPMono.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,ls=':',c='C0',label=r'KDP$_{\rm Mono}$')      
		if legend:
			ax[i,3].legend(fontsize=18,loc='upper right')
	else:
		ax[i,3].plot(KDP.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2)
	if xlabel:
		ax[i,3].set_xlabel(r'KDP [°km$^{-1}$]',fontsize=28)
	if largeKDP:
		#ax[i,3].set_xlim([-0.1,9])
		#ax[i,3].set_xticks([0,2,4,6,8])
		ax[i,3].set_xlim([-0.1,20])
		ax[i,3].set_xticks([0,5,10,15,20])
	else:
		ax[i,3].set_xlim([-0,3.2])
	#ax[0,2].set_xticks([0,0.5,1,1.5,2,2.5,3])
	ax[i,3].set_xticks([0,1,2,3])
	#ax[i,3].text(ax[i,3].get_xlim()[0]+0.04*(ax[i,3].get_xlim()[1]-ax[i,3].get_xlim()[0]),-42,'({}d)'.format(intToRoman(i+1)),fontsize=26)
	#ax[i,3].text(ax[i,3].get_xlim()[1]-0.25*(ax[i,3].get_xlim()[1]-ax[i,3].get_xlim()[0]),-42,'({}d)'.format(i+1),fontsize=24)
	#ax[i,3].set_xlim([-0.25,3])
	#ax[i,3].set_xticks([0,1,2,3]) 
	ZDR = ZDR.rolling(range=2).mean()
	if 'ZDR_Agg' in output and plotZDRsplit:
		if shade:
			ax[i,4].plot(ZDR.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,alpha=0.2)
			ax[i,4].plot(ZDR.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2).where(Temp_dwr<-8),output[ycoord],lw=2,label='ZDR')
			ax[i,4].plot(output.ZDR_Agg.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,c='C0',ls='-.',label='ZDR Agg')
			ax[i,4].plot(output.ZDR_Mono.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,c='C0',ls=':',label='ZDR Mono')
		else:
			ax[i,4].plot(ZDR.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2)
			ax[i,4].plot(output.ZDR_Agg.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,c='C0',ls='-.',label='ZDR Agg')
			ax[i,4].plot(output.ZDR_Mono.sel(wavelength=3.189,elevation=30,method='nearest',tolerance=2),output[ycoord],lw=2,c='C0',ls=':',label='ZDR Mono')
	else:
		if shade:
			ax[i,4].plot(ZDR,output[ycoord],c='C0',lw=2,alpha=0.2)
			ax[i,4].plot(ZDR.where(Temp_dwr<-8),output[ycoord],c='C0',lw=2,label='ZDR')

		else:
			ax[i,4].plot(ZDR,output[ycoord],c='C0',lw=2,label='ZDR')
	if xlabel:
		ax[i,4].set_xlabel(r'ZDR [dB]',fontsize=28)
	sZDR = sZDR.rolling(vel=5).mean()
	sZDRmax = sZDR.max(dim='vel')
	sZDRmax = sZDRmax.rolling(range=2).mean()
	if shade:
		ax[i,4].plot(sZDRmax,output[ycoord],lw=2,c='C1',alpha=0.2)
		ax[i,4].plot(sZDRmax.where(Temp_dwr<-8),output[ycoord],lw=2,label=r'sZDR$_{\rm max}$',c='C1')
		ax[i,4].fill_between([0,5],[-8,-8],color='grey',alpha=0.2)
	
	else:
		ax[i,4].plot(sZDRmax,output[ycoord],lw=2,label=r'sZDR$_{\rm max}$',c='C1')
	if legend:
		ax[i,4].legend(loc='upper right',fontsize=18)#,ncol=2)	
	ax[i,4].set_xlim([0,5])
	ax[i,4].set_xticks([0,1,2,3,4,5]) 
	#ax[i,4].text(ax[i,4].get_xlim()[0]+0.04*(ax[i,4].get_xlim()[1]-ax[i,4].get_xlim()[0]),-42,'({}e)'.format(intToRoman(i+1)),fontsize=26)  
	#ax[i,4].text(ax[i,4].get_xlim()[1]-0.25*(ax[i,4].get_xlim()[1]-ax[i,4].get_xlim()[0]),-42,'({}e)'.format(i+1),fontsize=24)  

	
	if move2zero:
		vel = output.vel*0.5 # spectrum is squished because of 30° elevation
		maxVel = vel.where(~np.isnan(sZDR)).max(dim='vel')+np.diff(vel)[0]
		vel2zero = vel-maxVel
	else:
		vel2zero = output.vel
	
	if shade:
		ax[i,5].pcolormesh(vel2zero.fillna(0).values.T,output[ycoord].values.reshape(len(output.Temp),1),sZDR.values,vmin=0,vmax=5,cmap=cmap,shading='auto',alpha=0.2)
		p1=ax[i,5].pcolormesh(vel2zero.fillna(0).values.T,output[ycoord].values.reshape(len(output.Temp),1),sZDR.where(output.Temp<-8).values,vmin=0,vmax=5,cmap=cmap,shading='auto')
		ax[i,5].fill_between([-1,0.05],[-8,-8],color='grey',alpha=0.2)
	
	else:
		p1=ax[i,5].pcolormesh(vel2zero.fillna(0).values.T,output[ycoord].values.reshape(len(output.Temp),1),sZDR.values,vmin=0,vmax=5,cmap=cmap,shading='auto')
	cb = plt.colorbar(p1,ax=ax[i,5],extend='both')
	cb.set_label('sZDR [dB]',fontsize=26)
	cb.set_ticks([0,1,2,3,4,5])
	cb.ax.tick_params(labelsize=24)
	if xlabel:
		ax[i,5].set_xlabel(r'v$^*_{\rm Doppler}$ [ms$^{-1}$]',fontsize=28)
	ax[i,5].set_xlim([-1,0.05])
	ax[i,5].set_xticks([-1,-0.5,0])
	#ax[i,5].set_xlim([-0.6,0.05])
	#ax[i,5].set_xticks([-0.5,-0.25,0])
	
	for ia,a in enumerate(ax[i,:]):
		#if ia == 0:
		#	a.set_ylabel('T [°C]',fontsize=24)
		if ylim:
			a.set_ylim(ylim)
			a.set_yticks(np.arange(ylim[1],ylim[0],10)[::-1])
		#else:
		#	a.set_yticks([0,-5,-10,-15,-20,-25,-30])
			#a.set_yticks([0,-10,-20,-30,-40])
		#else:
		#	#a.set_ylabel('')
		#	if ylim:
		#		a.set_ylim(ylim)
		#		a.set_yticks(np.arange(ylim[1],ylim[0],10)[::-1])
		#	else:
		#		a.set_yticks([0,-5,-10,-15,-20,-25,-30])
			#a.set_yticks([0,-10,-20,-30,-40])
			#a.set_yticklabels([])
		a.tick_params(which='both',labelsize=26)
		#a.set_ylim([0,-31])	
		a.grid()
	return ax
def plotConcOneRow(ax,mcTable,atmoFile,i,maxHeight=9000,ylim=None,dz=10,gridBaseArea=5):
	'''
	plot height profiles of superparticle number concentration. 
	or of real particles
	'''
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
	
	Heightrange = np.arange(0,maxHeight,dz)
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
	concTot = groupedTot.sum()['sMult']
	Temp = groupedTot.mean()['Temp']
	print((concAgg/(gridBaseArea*dz)).max())

	ax[i,0].plot((concTot/(gridBaseArea*dz)).values,Temp.values,label='All',lw=2)
	ax[i,0].plot((concAgg/(gridBaseArea*dz)).values,Temp.values,label='Aggregates',lw=2)
	ax[i,0].plot((concMono/(gridBaseArea*dz)).values,Temp.values,label='Monomers',lw=2)
	ax[i,0].set_xlabel('concentration per m$^{3}$',fontsize=22)
	#ax.set_ylabel('height [m]')
	#ax[i,0].set_ylabel('T [°C]',fontsize=22)
	if ylim:
		ax[i,0].set_ylim(ylim)
		ax[i,0].set_yticks(-1*np.arange(0,-1*ylim[1]+1,10))
	else:
		ax[i,0].set_ylim([0,np.min(Temp)-1])
	#ax[i,0].legend(fontsize=16)
	
	ax[i,0].grid()
	ax[i,0].tick_params(labelsize=20)
	ax[i,0].set_xlim([0,12000])
	#ax[i,0].text(ax[i,0].get_xlim()[0]+0.04*(ax[i,0].get_xlim()[1]-ax[i,0].get_xlim()[0]),-42,'({}a)'.format(i+1),fontsize=24)
	massWeight = mcTable.mTot*mcTable.sMult
	massWeightMono = mcTableMono.mTot*mcTableMono.sMult
	massWeightAgg = mcTableAgg.mTot*mcTableAgg.sMult
	groupedM = massWeight.groupby_bins('sHeight', Heightrange)
	groupedMMono = massWeightMono.groupby_bins('sHeight', Heightrange)
	groupedMAgg = massWeightAgg.groupby_bins('sHeight', Heightrange)
	
	meanMass = groupedM.sum() / concTot
	meanMassMono = groupedMMono.sum() / concMono
	meanMassAgg = groupedMAgg.sum() / concAgg
	
	ax[i,1].plot(meanMass.values,Temp.values,label='All',lw=2)
	ax[i,1].plot(meanMassAgg.values,Temp.values,label='Aggregates',lw=2)
	ax[i,1].plot(meanMassMono.values,Temp.values,label='Mono',lw=2)
	ax[i,1].set_xlabel('mean mass [kg]',fontsize=22)
	#ax.set_ylabel('height [m]')
	#ax[i,1].set_ylabel('T [°C]',fontsize=22)
	#ax[i,1].set_ylim([0,np.min(Temp)-1])
	if i == 0:
		ax[i,1].legend(fontsize=20,loc='upper right')
	ax[i,1].grid()
	ax[i,1].tick_params(labelsize=20)
	ax[i,1].xaxis.offsetText.set_fontsize(20)
	#ax[i,1].text(ax[i,1].get_xlim()[0]+0.04*(ax[i,1].get_xlim()[1]-ax[i,1].get_xlim()[0]),-42,'({}b)'.format(i+1),fontsize=24)
	if ylim:
		ax[i,1].set_ylim(ylim)
		ax[i,1].set_yticks(-1*np.arange(0,-1*ylim[1]+1,10))
	else:
		ax[i,1].set_ylim([0,np.min(Temp)-1])
	return ax

def plotOneRowObs(date,ax,i,ylim=None,xlabel=False,xlabel1=False,legend=False,ylabel=False,cmap='turbo',pad=0.02,shading=True):
	#dateStart = pd.to_datetime(date)
	#dateList = pd.date_range(dateStart, dateStart,freq='d')

	pathData = '/archive/meteo/external-obs/juelich/' #'/scratch/l/L.Terzi/campaign_aux_data/'
	pathPro = pathData+'tripex-pol-scan/processed_data/' # this contains the regridded and dealized spectra
	pathRes = pathData + 'campaign_aux_data/tripex-pol-scan/wband_scan/resampled/' # this contains resampled moments of w-band

	timesel = pd.to_datetime(date)#'20220210 18:50:59') #('20220206 04:21:41') #('20220215 19:43:55')
	timemin = timesel - pd.offsets.Minute(15)
	timemax = timesel + pd.offsets.Minute(15)
	timeminCEL = timesel-pd.offsets.Minute(15)
	timemaxCEL = timesel+pd.offsets.Minute(15)
	#quit()

	times2open = [timesel.strftime('%Y%m%d_%H')]#,(timesel + pd.offsets.Hour(1)).strftime('%Y%m%d_%H')] #timesel.strftime('%Y%m%d_%H')
	#[timesel.strftime('%Y%m%d_%H'),(timesel + pd.offsets.Hour(1)).strftime('%Y%m%d_%H')] 
	#[(timesel - pd.offsets.Hour(1)).strftime('%Y%m%d_%H'),timesel.strftime('%Y%m%d_%H'),(timesel + pd.offsets.Hour(1)).strftime('%Y%m%d_%H')]
	print(times2open)
	dataLV1CEL = xr.open_dataset('{path}{date}_CEL_moments_wband_scan.nc'.format(path=pathRes,date=timesel.strftime('%Y%m%d')))
	files = ['{path}/{year}/{month}/{day}/{datestr}_ZEN_regridded_LV0.nc'.format(path=pathPro,year=timesel.strftime('%Y'),month = timesel.strftime('%m'),
																												day = timesel.strftime('%d'),
																												datestr = d) for d in times2open] 
	dataAll = [xr.open_dataset(f) for f in files]
	print(dataAll)
	dataZEN = xr.merge(dataAll)#xr.open_mfdataset(files,combine='by_coords')
	#print(dataZEN)
	dataZENLV2 = xr.open_dataset('{path}/{year}/{month}/{day}/{year}{month}{day}_tripex_pol_scan_3fr_lv2.nc'.format(path=pathPro,year=timesel.strftime('%Y'),month = timesel.strftime('%m'),day = timesel.strftime('%d')))
	dataZENLV2['DWR_KaW'] = dataZENLV2.Ze.sel(freq=35.5e9) - dataZENLV2.Ze.sel(freq=94e9)
	dataZENLV2['DWR_XKa'] = dataZENLV2.Ze.sel(freq=9.6e9) - dataZENLV2.Ze.sel(freq=35.5e9)
	#print(dataZENLV2.offsetMean)
	dataZEN['SpecH_Ka'] =  10*np.log10(dataZEN.sZeH.sel(freq=35.5e9)) #+ dataZENLV2.offsetMean.sel(freq=35.5e9).reindex({'time':dataZEN.time},method='nearest') + 1.0 + dataZENLV2.atm_att_2way.sel(freq=35.5e9).reindex({'time':dataZEN.time},method='nearest')
#for t in dataZEN.time:
	#quit()
	#print(dataZEN)
	#quit()
	files = ['{path}/{year}/{month}/{day}/{datestr}_CEL_regridded_LV0.nc'.format(path=pathPro,year=timesel.strftime('%Y'),month = timesel.strftime('%m'),
																												day = timesel.strftime('%d'),
																												datestr = d) for d in times2open]
	dataAll = [xr.open_dataset(f) for f in files]
	dataCEL = xr.merge(dataAll)#xr.open_mfdataset(files,combine='by_coords')
	#print(dataCEL)
	radiosonde = xr.open_dataset('{path}tripex-pol-scan/Radiosondes/{date}.nc'.format(path=pathData,date = timesel.strftime('%Y%m%d_%H%M%S')))
	radiosonde['Time'] = radiosonde.Height#radiosonde.assign_corrds({'time':dataradiosonde.Altitude})
	dataRa = radiosonde.drop('Height').rename({'Time':'Height'})
	#dataRa = dataRa.rolling(Height=80,min_periods=1,center=True).mean()
	dataRa['Height'] = dataRa.Height -111
	dataRaindex = dataRa.reindex({'Height':dataZEN.range.values},method='nearest')
	Temp = dataRaindex.Temperature-273.15
	
	#dataZEN['MDV'] = ((dataZEN.SpecH_X*dataZEN.Vel).sum(dim='Vel'))/dataZEN['ZeH_X']
	sZesel = dataZEN.SpecH_Ka.dropna(dim='time',how='all').sel(time=timesel,method='nearest')
	sZDRsel = dataCEL.sZDR_rot.dropna(dim='time',how='all').sel(time=timesel-pd.offsets.Minute(10),method='nearest')

	dataCEL = dataCEL.sel(time=slice(timeminCEL,timemaxCEL)).mean(dim='time')
	#ZDR = 10*np.log10(dataCEL.ZeH_W/dataCEL.ZeV_W)
	#dataZEN = dataZEN.sel(time=slice(timemin,timemax)).mean(dim='time')
	#dataZENLV2 = dataZENLV2.sel(time=slice(timemin,timemax)).mean(dim='time')
	#dataCELLV1 = dataLV1CEL.sel(time=slice(timeminCEL,timemaxCEL)).mean(dim='time')
	dataZENLV2mean = dataZENLV2.sel(time=slice(timemin,timemax)).quantile([0.1, 0.5, 0.9],dim='time')
	dataCELLV1mean = dataLV1CEL.sel(time=slice(timeminCEL,timemaxCEL)).quantile([0.1, 0.5, 0.9],dim='time')
	
	dataZENLV2mean['Temp'] = Temp.rename({'Height':'range'})
	dataCELLV1mean['Temp'] = Temp.rename({'Height':'height'})

	ax[i,0].plot(dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.5).values,Temp.values,color='C0',lw=2,label='Ze',alpha=0.2)
	lns1=ax[i,0].plot(dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.5).where(dataZENLV2mean.Temp<-8).values,Temp.values,color='C0',lw=2,label='Ze')
      
	if shading:
		ax[i,0].fill_betweenx(Temp.values,dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.1).values,dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.9).values,color='C0',alpha=0.09)
		ax[i,0].fill_betweenx(Temp.values,dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.1).where(dataZENLV2mean.Temp<-8).values,dataZENLV2mean.Ze.sel(freq=35.5e9,quantile=0.9).where(dataZENLV2mean.Temp<-8).values,color='C0',alpha=0.2)
	if xlabel:
		ax[i,0].set_xlabel('Ze [dBz]',fontsize=32)
	ax[i,0].set_xlim([-40,25])
	#ax[i,0].set_xticks([-50,-30,-10,10,30])
	ax[i,0].set_xticks([-40,-20,0,20])
	#ax[i,0].text(ax[i,0].get_xlim()[0]+0.04*(ax[i,0].get_xlim()[1]-ax[i,0].get_xlim()[0]),-42,'({}a)'.format(intToRoman(i+1)),fontsize=26)
	#ax[i,0].text(ax[i,0].get_xlim()[1]-0.25*(ax[i,0].get_xlim()[1]-ax[i,0].get_xlim()[0]),-42,'({}a)'.format(i+1),fontsize=24)
	if ylabel:
		ax[i,0].set_ylabel('Temperature [°C]',fontsize=26)
	ax1 = ax[i,0].twiny()
	#dataZEN.MDV.plot(ax=ax1,y='range',color='red',lw=2)
      
	ax1.plot(dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.5),Temp,color='C1',lw=2,label='MDV',alpha=0.2)
	lns2=ax1.plot(dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.5).where(dataZENLV2mean.Temp<-8),Temp,color='C1',lw=2,label='MDV')
	if shading:
		ax1.fill_betweenx(Temp.values,dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.1).values,dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.9).values,color='C1',alpha=0.09)
		ax1.fill_betweenx(Temp.values,dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.1).where(dataZENLV2mean.Temp<-8).values,dataZENLV2mean.MDV.sel(freq=35.5e9,quantile=0.9).where(dataZENLV2mean.Temp<-8).values,color='C1',alpha=0.2)
	if xlabel1:
		ax1.set_xlabel(r'MDV [ms$^{-1}$]',fontsize=28,color='C1')
	ax1.tick_params(axis='both', which='major', labelsize=24,labelcolor='C1',color='C1')
	ax1.set_xlim([-4/3,0])
	ax1.set_xticks([-4/3,-1,-2/3,-1/3,0])
	ax1.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
	ax1.tick_params(labelsize=24)
	if legend:
		lns = lns1 + lns2
		labs = [l.get_label() for l in lns]
		ax[i,0].legend(lns, labs,fontsize=20,loc='upper left')

	ax[i,0].fill_between([-40,25],[-8,-8],color='grey',alpha=0.2)
      
	ax[i,1].plot(dataZENLV2mean.DWR_KaW.sel(quantile=0.5),Temp,color='C0',lw=2,label=r'DWR$_{\rm KaW}$',alpha=0.2)
	ax[i,1].plot(dataZENLV2mean.DWR_XKa.sel(quantile=0.5),Temp,color='C1',lw=2,label=r'DWR$_{\rm XKa}$',alpha=0.2)
      
	ax[i,1].plot(dataZENLV2mean.DWR_KaW.sel(quantile=0.5).where(dataZENLV2mean.Temp<-8),Temp,color='C0',lw=2,label=r'DWR$_{\rm KaW}$')
	ax[i,1].plot(dataZENLV2mean.DWR_XKa.sel(quantile=0.5).where(dataZENLV2mean.Temp<-8),Temp,color='C1',lw=2,label=r'DWR$_{\rm XKa}$')
      
	if shading:
		ax[i,1].fill_betweenx(Temp.values,dataZENLV2mean.DWR_KaW.sel(quantile=0.1).values,dataZENLV2mean.DWR_KaW.sel(quantile=0.9).values,color='C0',alpha=0.09)
		ax[i,1].fill_betweenx(Temp.values,dataZENLV2mean.DWR_XKa.sel(quantile=0.1).values,dataZENLV2mean.DWR_XKa.sel(quantile=0.9).values,color='C1',alpha=0.09)
		
		ax[i,1].fill_betweenx(Temp.values,dataZENLV2mean.DWR_KaW.sel(quantile=0.1).where(dataZENLV2mean.Temp<-8).values,dataZENLV2mean.DWR_KaW.sel(quantile=0.9).where(dataZENLV2mean.Temp<-8).values,color='C0',alpha=0.2)
		ax[i,1].fill_betweenx(Temp.values,dataZENLV2mean.DWR_XKa.sel(quantile=0.1).where(dataZENLV2mean.Temp<-8).values,dataZENLV2mean.DWR_XKa.sel(quantile=0.9).where(dataZENLV2mean.Temp<-8).values,color='C1',alpha=0.2)
	#ax[0,1].plot(DWRKaWsel,Temp,color='C0',lw=2,label='DWR KaW 90° elv')
	#ax[0,1].plot(DWRXKasel,Temp,color='C1',lw=2,label='DWR XKa 90° elv')
	if xlabel:
		ax[i,1].set_xlabel('DWR [dB]',fontsize=32)
	if legend:
		ax[i,1].legend(fontsize=20,loc='upper right')
	#ax[i,1].set_xlim([-0.1,7])
	#ax[i,1].set_xticks([0,2,4,6])
	ax[i,1].set_xlim([-0.1,8])
	ax[i,1].set_xticks([0,2,4,6,8])
	ax[i,1].fill_between([-0.1,8],[-8,-8],color='grey',alpha=0.2)
	#ax[i,1].text(ax[i,1].get_xlim()[0]+0.04*(ax[i,1].get_xlim()[1]-ax[i,1].get_xlim()[0]),-42,'({}b)'.format(intToRoman(i+1)),fontsize=26)
	#ax[i,1].text(ax[i,1].get_xlim()[1]-0.25*(ax[i,1].get_xlim()[1]-ax[i,1].get_xlim()[0]),-42,'({}b)'.format(i+1),fontsize=24)

	#SpecKa = dataZEN.SpecH_Ka.where(dataZEN.SpecH_Ka > 10**(-37/10))
	SpecKa = sZesel.where(sZesel > -37)
	plot1 = ax[i,2].pcolormesh(SpecKa.Vel.values,
							  Temp.values,
							  SpecKa.values,
							  cmap=cmap,vmin=-40,vmax=10,alpha=0.2)
	SpecKa = sZesel.where(sZesel > -37).where(dataZENLV2mean.Temp<-8)
	plot = ax[i,2].pcolormesh(SpecKa.Vel.values,
							  Temp.values,
							  SpecKa.values,
							  cmap=cmap,vmin=-40,vmax=10)
	cb = plt.colorbar(plot,ax=ax[i,2],aspect=20,extend='both')#,ticks=v1)
	cb.set_label('sZe [dBz]',fontsize=26)
	cb.ax.tick_params(labelsize=24)
	cb.set_ticks([-40,-30,-20,-10,0,10])
	#ax[1,1].set_ylabel('')
	if xlabel:
		ax[i,2].set_xlabel(r'v$_{\rm Doppler}$ [ms$^{-1}$]',fontsize=32)
	#ax[i,2].set_xlim([-2.6,1.1])
	#ax[1,1].set_xticks([-2,-1.5,-1,-0.5,0,0.5])
	#ax[i,2].set_xticks([-2,-1,0,1])
	ax[i,2].set_xlim([-2,0.5])
	ax[i,2].set_xticks([-2,-1,0])
	ax[i,2].fill_between([-2,0.5],[-8,-8],color='grey',alpha=0.2)
	
	#ax[i,2].text(ax[i,2].get_xlim()[0]+0.04*(ax[i,2].get_xlim()[1]-ax[i,2].get_xlim()[0]),-42,'({}c)'.format(intToRoman(i+1)),fontsize=26)
	#ax[i,2].text(ax[i,2].get_xlim()[1]-0.25*(ax[i,2].get_xlim()[1]-ax[i,2].get_xlim()[0]),-42,'({}c)'.format(i+1),fontsize=24)

	ax[i,3].plot(dataCELLV1mean.KDP.sel(quantile=0.5).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.5))),Temp,lw=2,color='C0',alpha=0.2)
	ax[i,3].plot(dataCELLV1mean.KDP.sel(quantile=0.5).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.5))).where(dataCELLV1mean.Temp<-8),Temp,lw=2,color='C0')
	if shading: 
		ax[i,3].fill_betweenx(Temp.values,dataCELLV1mean.KDP.sel(quantile=0.1).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.1))).values,dataCELLV1mean.KDP.sel(quantile=0.9).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.9))).values,color='C0',alpha=0.09)
		ax[i,3].fill_betweenx(Temp.values,dataCELLV1mean.KDP.sel(quantile=0.1).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.1))).where(dataCELLV1mean.Temp<-8).values,dataCELLV1mean.KDP.sel(quantile=0.9).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.9))).where(dataCELLV1mean.Temp<-8).values,color='C0',alpha=0.2)
	#ax[0,2].plot(dataCELLV1sel.KDP.where(~np.isnan(dataCELLV1sel.sZDRmax)),Temp,lw=2,color='C0')
	if xlabel:
		ax[i,3].set_xlabel(r'KDP [°km$^{-1}$]',fontsize=32)
	ax[i,3].set_xlim([-0,3.2])
	#ax[0,2].set_xticks([0,0.5,1,1.5,2,2.5,3])
	ax[i,3].set_xticks([0,1,2,3])
	ax[i,3].fill_between([0,3.2],[-8,-8],color='grey',alpha=0.2)
	#ax[0,2].text(0,-27,'(c)',fontsize=26)
	#ax[i,3].text(ax[i,3].get_xlim()[0]+0.04*(ax[i,3].get_xlim()[1]-ax[i,3].get_xlim()[0]),-42,'({}e)'.format(intToRoman(i+1)),fontsize=26)  
	#ax[i,3].text(ax[i,3].get_xlim()[1]-0.25*(ax[i,3].get_xlim()[1]-ax[i,3].get_xlim()[0]),-42,'({}e)'.format(i+1),fontsize=24)  

	#dataLV1CEL.ZDR.plot(ax=ax[1,0],y='height',lw=2,color='k')
	ax[i,4].plot(dataCELLV1mean.ZDR.sel(quantile=0.5).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.5))),Temp,lw=3,color='C0',label='ZDR',alpha=0.2)
	ax[i,4].plot(dataCELLV1mean.sZDRmax.sel(quantile=0.5),Temp,lw=3,color='C1',label=r'sZDR$_{\rm max}$',alpha=0.2)
	
	ax[i,4].plot(dataCELLV1mean.ZDR.sel(quantile=0.5).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.5))).where(dataCELLV1mean.Temp<-8),Temp,lw=3,color='C0',label='ZDR')
	ax[i,4].plot(dataCELLV1mean.sZDRmax.sel(quantile=0.5).where(dataCELLV1mean.Temp<-8),Temp,lw=3,color='C1',label=r'sZDR$_{\rm max}$')
	if shading:
		ax[i,4].fill_betweenx(Temp.values,dataCELLV1mean.ZDR.sel(quantile=0.1).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.1))).values,dataCELLV1mean.ZDR.sel(quantile=0.9).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.9))).values,color='C0',alpha=0.09)
		ax[i,4].fill_betweenx(Temp.values,dataCELLV1mean.sZDRmax.sel(quantile=0.1).values,dataCELLV1mean.sZDRmax.sel(quantile=0.9).values,color='C1',alpha=0.09)
            
		ax[i,4].fill_betweenx(Temp.values,dataCELLV1mean.ZDR.sel(quantile=0.1).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.1))).where(dataCELLV1mean.Temp<-8).values,dataCELLV1mean.ZDR.sel(quantile=0.9).where(~np.isnan(dataCELLV1mean.sZDRmax.sel(quantile=0.9))).where(dataCELLV1mean.Temp<-8).values,color='C0',alpha=0.2)
		ax[i,4].fill_betweenx(Temp.values,dataCELLV1mean.sZDRmax.sel(quantile=0.1).where(dataCELLV1mean.Temp<-8).values,dataCELLV1mean.sZDRmax.sel(quantile=0.9).where(dataCELLV1mean.Temp<-8).values,color='C1',alpha=0.2)
	if xlabel:
		ax[i,4].set_xlabel('ZDR [dB]',fontsize=32)#,color='grey'
	if legend:
		ax[i,4].legend(fontsize=20,loc='upper right')
	ax[i,4].set_xlim([0,5])
	ax[i,4].set_xticks([0,1,2,3,4,5]) 
	ax[i,4].fill_between([0,5],[-8,-8],color='grey',alpha=0.2)
	#ax[i,4].text(ax[i,4].get_xlim()[0]+0.04*(ax[i,4].get_xlim()[1]-ax[i,4].get_xlim()[0]),-42,'({}d)'.format(intToRoman(i+1)),fontsize=26)
	#ax[i,4].text(ax[i,4].get_xlim()[1]-0.25*(ax[i,4].get_xlim()[1]-ax[i,4].get_xlim()[0]),-42,'({}d)'.format(i+1),fontsize=24)
	#print(sZDRsel)
	plot1 = ax[i,5].pcolormesh(dataCEL.vel_rot.values-0.05,
				          Temp.values,
				          #dataCEL.sZDR_rot.values,
				          sZDRsel.sel(freq=94e9).values,
				          vmin=0,vmax=5,
				          cmap=cmap,alpha=0.2)
	plot = ax[i,5].pcolormesh(dataCEL.vel_rot.values-0.05,
				          Temp.values,
				          #dataCEL.sZDR_rot.values,
				          sZDRsel.where(dataCELLV1mean.Temp<-8).sel(freq=94e9).values,
				          vmin=0,vmax=5,
				          cmap=cmap)
	cb = plt.colorbar(plot,ax=ax[i,5],extend='both')
	cb.set_label('sZDR [dB]',fontsize=26)
	cb.set_ticks([0,1,2,3,4,5])
	cb.ax.tick_params(labelsize=24)
	if xlabel:
		ax[i,5].set_xlabel(r'v$_{\rm Doppler}$ [ms$^{-1}$]',fontsize=32)
	ax[i,5].set_xlim([-1,0.05])
	ax[i,5].set_xticks([-1,-0.5,0])
	ax[i,5].fill_between([-1,0.05],[-8,-8],color='grey',alpha=0.2)
	#ax[i,5].text(ax[i,5].get_xlim()[0]+0.04*(ax[i,5].get_xlim()[1]-ax[i,5].get_xlim()[0]),-42,'({}f)'.format(intToRoman(i+1)),fontsize=26)
	#ax[i,5].text(ax[i,5].get_xlim()[1]-0.25*(ax[i,5].get_xlim()[1]-ax[i,5].get_xlim()[0]),-42,'({}f)'.format(i+1),fontsize=24)
	
	for ia,a in enumerate(ax[i,:]):
		if ylim:
			a.set_ylim(ylim)
			a.set_yticks(np.arange(ylim[1],ylim[0],10)[::-1])
		else:
			a.set_yticks([0,-5,-10,-15,-20,-25,-30])
		a.tick_params(which='both',labelsize=24)
		a.grid()

	return ax
	
	

def wavg(group):
    d = group['sPhi']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgD(group):
    d = group['dia_cm']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgDm(group):
    d = group['dia']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgM(group):
    d = group['mTot_g']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgMkg(group):
    d = group['mTot']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgRho(group):
    d = group['sRho_tot']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgFrozenFraction(group):
    d = group['frozen_fraction']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgNmono(group):
    d = group['sNmono']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgTemp(group):
    d = group['iniTemp']
    w = group['sMult']
    return (d * w).sum() / w.sum()



def plotPropSpecParallel(ax,heightRange,heightRes,mcTable,velBins,prop,plotTemp=True,savefig=False,cbar=True,gridBaseArea=np.array([5.0]),diff=False,mcTable1=None):
    import multiprocessing
    from multiprocessing import Process, Queue
    #binnedXR = xr.Dataset()
    n_cores = 6
    pool = multiprocessing.Pool(n_cores)
    #print(len(gridBaseArea),len(heightRange[0:-1]))
    if len(gridBaseArea) > 1:
        args = [(heightEdge0,heightRes,mcTable,velBins,prop,gridBaseArea[i],plotTemp) for i,heightEdge0 in enumerate(heightRange[0:-1])]
    else:
        args = [(heightEdge0,heightRes,mcTable,velBins,prop,gridBaseArea,plotTemp) for heightEdge0 in heightRange[0:-1]]
    result = pool.starmap(proOneHeightDopplerSpec,args)
    print('starmap done')
    #for tmpXR in pool.starmap(proOneHeightDopplerSpec,args):
    #    #print(binnedXR,tmpXR)
    #    binnedXR = xr.merge([binnedXR,tmpXR])
    #binnedXR = xr.merge([tmpXR for tmpXR in pool.starmap(proOneHeightDopplerSpec,args)])
    result = [x for x in result if x is not None]
    #print(result)
    binnedXR = xr.merge(result)
    print('binned done')
    #binnedXR = binnedXR.where(~np.isnan(binnedXR['sHeight']),drop=True)
    #print(binnedXR)
    import pickle
    with open('../plotting/homeyer_rainbow.pkl', 'rb') as f:
        cmap_homeyer = pickle.load(f)

    if plotTemp:
        yvar = 'Temp'
        binnedXR = binnedXR.where(~np.isnan(binnedXR['Temp']), drop=True)
    
    else:
        yvar = 'sHeight'
        binnedXR = binnedXR.where(~np.isnan(binnedXR['sHeight']), drop=True)
    #print(binnedXR)
    if prop == 'dia':
        vmin = -2;vmax = 1.4 #1.7
        cmap = cmap_homeyer#'turbo'#colmap.managua.copy()
        #cmap.set_extremes(under='bisque', over='Grey') 
        cbar_label = r'D$_{\mathrm{max}}$ [mm]'
        extend = 'both'
    elif prop == 'sPhi':
        vmin=-2;vmax=1.5
        top = cm.get_cmap('cool',76)
        bottom = cm.get_cmap('autumn',101)
        top =  top(np.linspace(0, 1, 76))
        bottom = bottom(np.linspace(0, 1, 101))
        top[0] = colors.to_rgba('k')
        bottom[-1] = colors.to_rgba('k')
        newcolors = np.vstack((bottom,
                                top))
        cmap = ListedColormap(newcolors)
        cmap.set_extremes(under='crimson', over='mediumvioletred')
        cbar_label = 'aspect ratio'
        extend = 'both'
    elif prop == 'sNmono':
        vmin = 1;vmax = 200
        newcolors = cmap_homeyer(np.linspace(0,1,vmax))#cm.get_cmap('turbo')(np.linspace(0,1,vmax))#colmap.managua(np.linspace(0,1,vmax))
        newcolors[:1, :] = colors.to_rgba('magenta')
        cmap = ListedColormap(newcolors)
        #cmap.set_extremes(under='blue', over='Grey') 
        cbar_label = 'Number of monomers'
        extend = 'max'
    elif prop == 'frozen_fraction':
        vmin = 0;vmax = 1
        #cmap = 'turbo'
        top = cm.get_cmap('turbo',50)
        bottom = cm.get_cmap('Greys',50)
        top =  top(np.linspace(0, 1, 50))
        bottom = bottom(np.linspace(0, 1, 50))
        #top[0] = colors.to_rgba('k')
        #bottom[-1] = colors.to_rgba('k')
        newcolors = np.vstack((bottom,
                                top))
        cmap = ListedColormap(newcolors)
        #cmap.set_extremes(under='blue', over='Grey') 
        cbar_label = 'Frozen fraction'
        extend = 'neither'
    elif prop == 'number_conc':
        vmin = 0;vmax = 4
        cmap = cmap_homeyer#'turbo'#colmap.managua.copy()
        #cmap.set_extremes(under='bisque', over='Grey') 
        cbar_label = r'Number conc. [m$^{-3}$]'
        extend = 'both'
    elif prop == 'mTot':
        vmin = -8;vmax = -2
        #cmap = colmap.batlow.copy()#getNewNipySpectral()
        #cmap.set_extremes(under='blue', over='red')
        cmap = cmap_homeyer#'turbo'#colmap.managua.copy()
        #cmap.set_extremes(under='bisque', over='Grey') 
        cbar_label = r'mass [g]'
        extend = 'both'
    elif prop == 'sRho_tot':
        vmin = 0;vmax = 1000
        #cmap = colmap.batlow.copy()#getNewNipySpectral()
        cmap = cmap_homeyer#'turbo'#colmap.managua.copy()
        cbar_label = r'$\rho$ [kgm$^{-3}$]'
        extend = 'neither'
    elif prop == 'iniTemp':
        vmin = -50; vmax = 0
        #cmap = colmap.batlow.copy()#getNewNipySpectral()
        #cmap = 'jet'#colmap.managua.copy()
        cbar_label = r'T$_{\mathrm{ini}}$ [°C]'
        extend = 'neither'
        bottom = cm.get_cmap('cool_r',101)
        top = cm.get_cmap('autumn_r',67)
        top =  top(np.linspace(0, 1, 67))
        bottom = bottom(np.linspace(0, 1, 101))
        #top[0] = colors.to_rgba('k')
        #bottom[-1] = colors.to_rgba('k')
        newcolors = np.vstack((bottom,
                                top))
        cmap = ListedColormap(newcolors)
    else:
        print(prop+' not yet defined')
    print(np.isnan(binnedXR.vel).any())
    print(np.isnan(binnedXR[yvar]).any())
    print(binnedXR[yvar])
    if (prop == 'dia' or prop == 'number_conc' or prop == 'mTot' or prop == 'sPhi'):
		
        plot=ax.pcolormesh(binnedXR.vel,binnedXR[yvar],binnedXR[prop].T,cmap=cmap,norm=colors.LogNorm(vmin=10**vmin,vmax=10**vmax))#,cmap=cmap,add_colorbar=False)
    else:
        plot=ax.pcolormesh(binnedXR.vel,binnedXR[yvar],binnedXR[prop].T,cmap=cmap,vmin=vmin,vmax=vmax)
    if cbar==True:
        cb = plt.colorbar(plot,ax=ax,pad=0.02,aspect=20,extend=extend)#,ticks=v1)
        cb.set_label(cbar_label,fontsize=18)
        cb.ax.yaxis.offsetText.set_fontsize(16)
        cb.ax.tick_params(labelsize=16)
        if prop == 'iniTemp':
          cb.ax.invert_yaxis()    
    ax.set_xlabel(r'Velocity [ms$^{-1}$]',fontsize=20)
    #ax.set_xlim([-1.5,0])
    #ax.set_xticks([-1.5,-1,-0.5,0])
    print('done with plot')
    
    return ax

  
