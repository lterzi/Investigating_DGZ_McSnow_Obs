import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
import pandas as pd

data = pd.read_csv('kanji_contour.csv', header=None, skiprows=1, names=['x', 'y'])
data1 = data[0:15].drop_duplicates().set_index('y').sort_index()
data2 = data[16:].drop_duplicates().set_index('y').sort_index()
data1 = data1.reindex(data2.index, method='nearest')

#print(data1t,data2)
#quit()

dataPath = '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/SimpleFrag/'


#1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend10800_nh13000_nh28500_ncl200_nclmass4.8_nuclType6_at0_stick5_agggeo1_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_ncl+24
#path = '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/SimpleFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend10800_nh13000_nh28500_ncl100_nclmass4.8_nuclType6_at0_stick5_agggeo1_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_ncl+24/'
path = '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/SimpleFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend10800_nh13000_nh28500_ncl200_nclmass4.8_nuclType6_at0_stick5_agggeo1_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_ncl+24/'
#path = '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/SimpleFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend10800_nh13000_nh28500_ncl100_nclmass4.8_nuclType6_at0_stick5_agggeo1_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_-0.2ncl/'
#path = '/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/SimpleFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend10800_nh13000_nh28500_ncl10_nclmass4.8_nuclType6_at0_stick5_agggeo1_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_-0.15ncl/'
#path='/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/SimpleFrag/1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend10800_nh13000_nh28500_ncl150_nclmass4.8_nuclType6_at0_stick5_agggeo1_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_ncl+24/'
#expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh14800_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick5_agggeo1_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_ncl+24'
#expID = '1d_habit_habit1_IGF2_xi50_nz200_dtc5_fpm2_0_mult1_frag1_Dmode75_timeend36000_nh13000_nh28500_ncl200_nclmass4.8_nuclType6_at3_stick5_agggeo1_spkernsig0_ba500_domtop8500._atmo2_radiosondes_juelich_20220206_042141_ncl+24' 
#path = dataPath+expID+'/'
mcTable = xr.open_dataset(path+'/mass2fr.nc')
box_area = path.split('ba')[1].split('_')[0]
box_area=float(box_area)/100
print(mcTable)
selTime = mcTable['time'].max()
times = mcTable['time']
#mcTable = mcTable.sort_values('sHeight')
mcTable = mcTable.where(times==selTime,drop=True)
mcTable = mcTable.sortby('sHeight').set_index(index='sHeight').rename({'index':'sHeight'})
#print(mcTable)
#quit()
atmoFile = np.loadtxt(path+'/atmo.dat')

#quit()
height = atmoFile[:,0]
Temp = atmoFile[:,2] -273.15
atmoPD = pd.DataFrame(data=Temp,index=height,columns=['Temp'])
atmoPD.index.name='sHeight'
atmoXR = atmoPD.to_xarray()
atmoReindex = atmoXR.reindex_like(mcTable,method='nearest')
mcTableTmp = xr.merge([atmoReindex,mcTable])
mcTableTmp['ini_temp'] = mcTableTmp['ini_temp'] - 273.15
print(mcTableTmp)

#DGL = mcTableTmp.where(mcTableTmp['ini_temp'] > -20,drop=True)
#DGL = DGL.where(DGL['ini_temp'] < -10,drop=True)
#print(DGL.sHeight.min(),DGL.sHeight.max(),10)

heights = np.arange(3100,mcTableTmp.sHeight.max(),10)
print(heights)
conc = np.zeros(len(heights))
Temps = np.zeros(len(heights))
vol = box_area*np.diff(heights)[0]
print(vol)
for i,height in enumerate(heights): 
    print(height)
    Temp = mcTableTmp.Temp.where(mcTableTmp['sHeight'] > height,drop=True)
    Temp = Temp.where(Temp['sHeight'] <= height+10,drop=True)
    
    ncl_particles = mcTableTmp.where(mcTableTmp.ini_temp <= Temp.max(),drop=True)
    ncl_particles = ncl_particles.where(ncl_particles.ini_temp >= Temp.min(),drop=True)
    #print(ncl_particles)
    #quit()
    conc[i] = ncl_particles['sMult'].sum()/vol/1000
    Temps[i] = Temp.mean()




print(conc)
window_size=5
weights = np.ones(window_size)/window_size
conc_avg = np.convolve(conc,weights,mode='valid')
Temps_avg = np.convolve(Temps,weights,mode='valid')

fig,ax = plt.subplots(figsize=(7,5),constrained_layout=True)
ax.semilogx(conc_avg,Temps_avg,c='C1')
ax.fill_betweenx(data2.index, data1['x'], data2['x'], alpha=0.5)
#plt.semilogy(Temps,conc)

#plt.ylim([10**-6,10**4])
#plt.xlim([-40,-5])
ax.set_xlabel('Concentration [#/L]',fontsize=18)
ax.set_ylabel('Temperature [°C]',fontsize=18)
ax.tick_params(labelsize=16)
ax.grid()
ax.set_ylim([-10,-50])
plt.savefig('plots/nucleated_particles_nucl-50_-10_compKanji.png')
plt.savefig('plots/nucleated_particles_nucl-50_-10_compKanji.pdf')
plt.show()

# fig,ax = plt.subplots(figsize=(7,5),constrained_layout=True)
# ax.semilogx(conc_avg,Temps_avg,c='C0',lw=3)
# #ax.fill_betweenx(data1t.index,data1t['x'],data2['x'],alpha=0.5)
# #plt.semilogy(Temps,conc)

# #plt.ylim([10**-6,10**4])
# #plt.xlim([-40,-5])
# ax.set_xlabel('Concentration [#/L]',fontsize=24)
# ax.set_ylabel('Temperature [°C]',fontsize=24)
# ax.tick_params(labelsize=22)
# ax.grid()
# ax.set_ylim([-10,-50])
# plt.savefig('nucleated_particles_nucl_cold.png')
# plt.show()