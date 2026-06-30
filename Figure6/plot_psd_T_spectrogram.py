import xarray as xr
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from string import ascii_lowercase
import pickle
import matplotlib.colors as colors
import multiprocessing
from matplotlib import cm
import warnings
from matplotlib.colors import ListedColormap
warnings.filterwarnings('ignore')

def plotPropSpecParallel(ax,heightRange,heightRes,mcTable,bins,prop,plotTemp=True,savefig=False,cbar=True,gridBaseArea=np.array([5.0]),diff=False,mcTable1=None,yvar = 'Temp',xvar='vel',aggs=False):
    n_cores = 6
    pool = multiprocessing.Pool(n_cores)
    ycoord_name = 'Temp' if plotTemp else 'sHeight'
    #print(len(gridBaseArea),len(heightRange[0:-1]))
    if len(gridBaseArea) > 1:
        args = [(heightEdge0,heightRes,mcTable,bins,prop,gridBaseArea[i],plotTemp,xvar) for i,heightEdge0 in enumerate(heightRange[0:-1])]
    else:
        args = [(heightEdge0,heightRes,mcTable,bins,prop,gridBaseArea,plotTemp,xvar) for heightEdge0 in heightRange[0:-1]]
    result = pool.starmap(proOneHeightDopplerSpec,args)
    print('starmap done')
    result = [x for x in result if x is not None]
    binnedXR = xr.merge(result)
    #print(np.isnan(binnedXR.all()))
    #quit()
    print('binned done')

    binnedXR = binnedXR.where(~np.isnan(binnedXR[ycoord_name]), drop=True)

    if prop == 'dvel_dh':
        # Convert mean velocity field to its y-coordinate gradient.
        dvel = np.gradient(binnedXR['dvel_dh'].values, axis=1)
        dy = np.gradient(binnedXR[ycoord_name].values)
        binnedXR['dvel_dh'].values = dvel / dy[np.newaxis, :]

    print(np.isnan(binnedXR.all()))
    #quit()
    
    #print(binnedXR)
    if prop == 'number_conc':
        vmin = 0;vmax = 4
        cmap = 'turbo'#colmap.managua.copy()
        #cmap.set_extremes(under='bisque', over='Grey') 
        cbar_label = r'Number conc. [m$^{-3}$]'
        extend = 'both'
    elif prop == 'mTot':
        vmin = -8;vmax = -4
        #cmap = colmap.batlow.copy()#getNewNipySpectral()
        #cmap.set_extremes(under='blue', over='red')
        cmap = 'turbo'#colmap.managua.copy()
        #cmap.set_extremes(under='bisque', over='Grey') 
        cbar_label = r'mass [g]'
        extend = 'both'
    elif prop == 'vel':
        vmin = -1.2;vmax = 0
        #cmap = colmap.batlow.copy()#getNewNipySpectral()
        #cmap.set_extremes(under='blue', over='red')
        cmap = 'turbo_r'#colmap.managua.copy()
        #cmap.set_extremes(under='bisque', over='Grey') 
        cbar_label = r'velocity [m/s]'
        extend = 'both'
    elif prop == 'dvel_dh':
        vmin = -0.03;vmax = 0.03
        cmap = 'RdBu_r'
        if ycoord_name == 'sHeight':
            cbar_label = r'$\partial v / \partial h$ [s$^{-1}$]'
        else:
            cbar_label = r'$\partial v / \partial T$ [m s$^{-1}$ K$^{-1}$]'
        extend = 'both'
    elif prop == 'sRho_tot':
        if aggs:             
            vmin = 0;vmax = 200
        else:
            vmin = 400;vmax = 900
        #cmap = colmap.batlow.copy()#getNewNipySpectral()
        cmap = 'turbo'#colmap.managua.copy()
        cbar_label = r'$\rho$ [kgm$^{-3}$]'
        extend = 'neither'
    elif prop == 'sPhi':
        # Target physical range is 0.1 to 3.0 and keep phi=1 as black.
        vmin = np.log10(1e-1)
        vmax = np.log10(3.0)
        n_total = 177
        frac_below_one = (0.0 - vmin) / (vmax - vmin)
        n_bottom = int(np.clip(np.round(n_total * frac_below_one), 2, n_total - 2))
        n_top = n_total - n_bottom

        top = cm.get_cmap('cool', n_top)
        bottom = cm.get_cmap('autumn', n_bottom)
        top = top(np.linspace(0, 1, n_top))
        bottom = bottom(np.linspace(0, 1, n_bottom))
        top[0] = colors.to_rgba('k')
        bottom[-1] = colors.to_rgba('k')
        newcolors = np.vstack((bottom,
                                top))
        cmap = ListedColormap(newcolors)
        cmap.set_extremes(under='crimson', over='mediumvioletred')
        cbar_label = 'aspect ratio'
        extend = 'both'
    elif prop == 'area':
        vmin = -9;vmax = -6
        cmap = 'turbo'#colmap.managua.copy()
        #cmap.set_extremes(under='bisque', over='Grey') 
        cbar_label = r'area [m$^2$]'
        extend = 'both'
    print(binnedXR)
    print(np.isnan(binnedXR[xvar]).any())
    print(np.isnan(binnedXR[ycoord_name]).any())
    print(binnedXR[ycoord_name])
    if (prop == 'dia' or prop == 'number_conc' or prop == 'mTot' or prop == 'sPhi' or prop == 'area'):
		
        plot=ax.pcolormesh(binnedXR[xvar],binnedXR[ycoord_name],binnedXR[prop].T,cmap=cmap,norm=colors.LogNorm(vmin=10**vmin,vmax=10**vmax))#,cmap=cmap,add_colorbar=False)
    else:
        plot=ax.pcolormesh(binnedXR[xvar],binnedXR[ycoord_name],binnedXR[prop].T,cmap=cmap,vmin=vmin,vmax=vmax)
    if cbar==True:
        cb = plt.colorbar(plot,ax=ax,pad=0.02,aspect=20,extend=extend)#,ticks=v1)
        cb.set_label(cbar_label,fontsize=18)
        cb.ax.yaxis.offsetText.set_fontsize(16)
        cb.ax.tick_params(labelsize=16)
    print('done with plot')
    
    return ax
def proOneHeightDopplerSpec(heightEdge0,heightRes,mcTable,velBins,prop,gridBaseArea,plotTemp,xvar):
    heightEdge1 = heightEdge0 + heightRes
    mcTableTmp = mcTable.where((mcTable['sHeight']>heightEdge0) &
                            (mcTable['sHeight']<=heightEdge1),drop=True)
    mcTableTmp = mcTableTmp.to_dataframe()
    if plotTemp:
        ycoord = np.asarray(mcTableTmp['Temp'].mean())
        yvar = 'Temp'
    else: 
        ycoord = np.asarray(mcTableTmp['sHeight'].mean())
        yvar = 'sHeight'
    # cut into bins of the selected x variable
    binVel,sVel = pd.cut(mcTableTmp[xvar],bins=velBins,retbins=True)
    #group according to velocity bins
    grouped = mcTableTmp.groupby(binVel)
    #print('grouped done')
    
    # apply sMult as weight
    if prop == 'number_conc':
        volume = heightRes*gridBaseArea
        weighted =grouped['sMult'].sum()/volume #grouped['sMult'].count()# grouped['sMult'].sum() #np.log10(grouped['sMult'].sum())
    elif prop == 'mTot':
        weighted = grouped.apply(wavgMkg)*1e3
    elif prop == 'sRho_tot':
        weighted = grouped.apply(wavgRho)
    elif prop == 'vel':
        weighted = grouped.apply(wavgVel)
    elif prop == 'dvel_dh':
        weighted = grouped.apply(wavgVel)
    elif prop == 'sPhi':
        weighted = grouped.apply(wavgPhi)
    elif prop == 'area':
        weighted = grouped.apply(wavgArea)
    binnedXR = xr.DataArray(weighted.values.reshape(len(weighted),1),
                                dims=(xvar,yvar),
                                coords={yvar:ycoord.reshape(1),xvar:velBins[0:-1]},name=prop)
    return binnedXR
def wavgMkg(group):
    d = group['mTot']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgVel(group):
    d = group['vel']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgRho(group):
    d = group['sRho_tot']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgPhi(group):
    d = group['sPhi']
    w = group['sMult']
    return (d * w).sum() / w.sum()
def wavgArea(group):
    d = group['area']
    w = group['sMult']
    return (d * w).sum() / w.sum()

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
###########################################################################################################
dataPath = '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/NewAggsFrag/'
#-- define colormaps
with open('../plotting/homeyer_rainbow.pkl', 'rb') as f:
    cmap_homeyer = pickle.load(f)

# You can use it anywhere in your code now
cmap = cmap_homeyer  # or rename to whatever you like
cmap = 'turbo'
expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh14800_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick2_agggeo5_habitratio3_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_changed_frag'
inputPath = dataPath+expID+'/'
mcTable = xr.open_dataset(inputPath+'mass2fr.nc')
#for var in mcTable:
#    print(var)
#quit()
selTime = mcTable['time'].max()
times = mcTable['time']
#mcTable = mcTable.sort_values('sHeight')
mcTable = mcTable.where(times==selTime,drop=True)
mcTable['vel'] = -1*mcTable['vel']
mcTable = mcTable.sortby('sHeight').set_index(index='sHeight').rename({'index':'sHeight'})
atmoFile = np.loadtxt(inputPath+'atmo.dat')
#print(atmoFile)
#quit()
#plot.plotAtmo(atmoFile,inputPath)
height = atmoFile[:,0]
Temp = atmoFile[:,2] -273.15
atmoPD = pd.DataFrame(data=Temp,index=height,columns=['Temp'])
atmoPD.index.name='sHeight'
atmoXR = atmoPD.to_xarray()
atmoReindex = atmoXR.reindex_like(mcTable,method='nearest')
mcTableTmp = xr.merge([atmoReindex,mcTable])
mcTableAgg = mcTableTmp.where(mcTableTmp.sNmono>1,drop=True)
mcTableMono = mcTableTmp.where(mcTableTmp.sNmono==1,drop=True)

velBins = np.linspace(-3,0,100)
bins = 10**np.linspace(-5,-2,100)
heightRes = 36
heightRange = np.arange(0, 8500, heightRes)
varVec = ['dvel_dh','sPhi','sRho_tot','area']

fig = plt.figure(figsize=(19,8), constrained_layout=True)
subfigs = fig.subfigures(nrows=2, ncols=1, hspace=0.02)
ax = np.empty((2, 4), dtype=object)

row_specs = [
    ('Monomers', mcTableMono, False),
    ('Aggregates', mcTableAgg, True),
]

for r, (row_title, table, is_agg) in enumerate(row_specs):
    ax[r, :] = subfigs[r].subplots(ncols=4, nrows=1, sharex=True, sharey=True)
    subfigs[r].suptitle(row_title, fontsize=20)
    for i, var in enumerate(varVec):
        print(var)
        ax[r, i] = plotPropSpecParallel(
            ax[r, i],
            heightRange,
            heightRes,
            table,
            bins,
            var,
            xvar='dia',
            aggs=is_agg,
        )

for a,let in zip(ax.flatten(),ascii_lowercase):
    setlabel(a,'({})'.format(let),loc='upper right',prop={'size':20})
    a.set_ylim([-10,-25])#[mcTableTmp['Temp'].max()+0.1,mcTableTmp['Temp'].min()-0.1])
    a.set_xscale('log')
    #a.set_xlim([-1.5,0])
    a.tick_params(axis='both',labelsize=16)
    a.grid()
    
fig.supylabel('Temperature [°C]',fontsize=20)
fig.supxlabel(r'D$_{\rm max}$ [m]', fontsize=20)
plt.savefig('PSD_T_spectrogram_aggs_mono_4paper.png')
#plt.savefig('PSD_T_spectrogram_aggs_mono_4paper.pdf')