import xarray as xr
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import glob

def speHumi2RelHum(speHum, temp, press):
    w = speHum/(1-speHum)
    es = 611*np.exp(17.27*(temp - 273.16)/(237.3 + (temp - 273.16)))
    ws = 0.622*(es/(press-es))      
    relHum = 100 *(w/ws)
    
    return relHum

def relHum2specHum(datasel,rhi=False,offset=False):
    if rhi==True:
        relHum = calc_rh_from_rhi(datasel)    
    else:
        if offset == True:
            relHum = datasel['rh_offset']
        else:
            relHum = datasel['Humidity']
    es = 611*np.exp(17.27*(datasel['Temperature'] - 273.16)/(237.3 + (datasel['Temperature'] - 273.16)))
    e = relHum/100*es
    Rv = 461.5; Rl = 287.05 #specific gas constant for water vapour and dry air (in J/kg/K)
    rho_w = e/(Rv*datasel['Temperature']); rho_l = (datasel['Pressure']-e)/(Rl*datasel['Temperature'])# density of wet and dry air
    qv = rho_w/(rho_l+rho_w)
    
    return qv
def psatw(atmo): #PURE ELEMENTAL FUNCTION psat_water( T ) result ( psatw ) in mo_atmo.f90
    '''
    calculate relative humidity with respect to water from temperature
    INPUT: atmo: dictionary which must contain numpy arrays including the key T
    '''
    constants = dict() #collection of coefficients from McSnow
    constants["T_3"] =  273.15 #! [K]     melting temperature of ice/snow #from mo_atmotypes
    constants["A_w"]  = 1.72693882e1 #, &  !..constant in saturation pressure - liquid #from mo_atmotypes
    constants["B_w"]  = 3.58600000e1  #!..constant in saturation pressure - liquid #from mo_atmotypes
    constants["e_3"]  = 6.10780000e2  #!..saturation pressure at T = T_3#from mo_atmotypes
    return constants["e_3"] * np.exp(constants["A_w"] * (atmo["Temperature"]-constants["T_3"]) / (atmo["Temperature"]-constants["B_w"]))

def psati(atmo): #PURE ELEMENTAL FUNCTION psat_water( T ) result ( psatw ) in mo_atmo.f90
    '''
    calculate relative humidity with respect to ice from temperature
    INPUT: atmo: dictionary which must contain numpy arrays including the key T
    '''
    constants = dict() #collection of coefficients from McSnow
    constants["T_3"] =  273.15 #! [K]     melting temperature of ice/snow #from mo_atmotypes
    constants["A_i"]  = 2.18745584e1 #, &  !..constant in saturation pressure - ice #from mo_atmotypes
    constants["B_i"]  = 7.66000000e0  #!..constant in saturation pressure - ice #from mo_atmotypes
    constants["e_3"]  = 6.10780000e2  #!..saturation pressure at T = T_3#from mo_atmotypes
    return constants["e_3"] * np.exp(constants["A_i"] * (atmo["Temperature"]-constants["T_3"]) / (atmo["Temperature"]-constants["B_i"]))

def calc_rhi(atmo,double=False, offset=False): #calculate rh over ice from rh over water and saturation pressure equation in SB
    '''
    calculate the relative humidity with respect to ice from the relative humidity with respect to water and temperature
    INPUT:  atmo: dictionary which must contain numpy arrays including the keys rh and T
    '''

    psat_w = psatw(atmo)
    psat_i = psati(atmo)
    rhi = psat_w/psat_i*atmo["Humidity"]
    return rhi

def calc_rh_from_rhi(atmo):
    '''
    calculate the relative humidity with respect to water from the relative humidity with respect to ice and temperature
    INPUT:  atmo: dictionary which must contain numpy arrays including the keys rh and T
    '''
    psat_w = psatw(atmo)
    psat_i = psati(atmo)
    rh = psat_i/psat_w*atmo['rhi_offset']
    return rh

# path to radiosondes:    
pathRadio = '/archive/meteo/external-obs/juelich/tripex-pol-scan/Radiosondes/'#'/data/obs/site/jue/radiosondes/Vaisala/' 
files = sorted(glob.glob(pathRadio+'20220206*.nc'))
#quit()
file1 = files[0]
file2 = files[1]
file = files[2]
file3 = files[3]
data = xr.open_dataset(file)# open file
data1 = xr.open_dataset(file1)# open file
data2 = xr.open_dataset(file2)# open file
data3 = xr.open_dataset(file3)# open file
#print(data)

data['Pressure'] = data.Pressure *100
data['Temperature'] = data.Temperature#-273.15
data['Temperature_cel'] = data.Temperature-273.15 # temperature in celsius. need in Kelvin too for calculation of RHi
data['Humidity'] = data.Humidity
data['specific_humidity'] = relHum2specHum(data)
data['Humidity_ice'] = calc_rhi(data)
data['WindSpeed'] = data.WindSpeed
data['Height'] = data.Height

data1['Pressure'] = data1.Pressure *100
data1['Temperature'] = data1.Temperature#-273.15
data1['Temperature_cel'] = data1.Temperature-273.15 # temperature in celsius. need in Kelvin too for calculation of RHi
data1['Humidity'] = data1.Humidity
data1['specific_humidity'] = relHum2specHum(data1)
data1['Humidity_ice'] = calc_rhi(data1)
data1['WindSpeed'] = data1.WindSpeed
data1['Height'] = data1.Height

data2['Pressure'] = data2.Pressure *100
data2['Temperature'] = data2.Temperature#-273.15
data2['Temperature_cel'] = data2.Temperature-273.15 # temperature in celsius. need in Kelvin too for calculation of RHi
data2['Humidity'] = data2.Humidity
data2['specific_humidity'] = relHum2specHum(data2)
data2['Humidity_ice'] = calc_rhi(data2)
data2['WindSpeed'] = data2.WindSpeed
data2['Height'] = data2.Height

data3['Pressure'] = data3.Pressure *100
data3['Temperature'] = data3.Temperature#-273.15
data3['Temperature_cel'] = data3.Temperature-273.15 # temperature in celsius. need in Kelvin too for calculation of RHi
data3['Humidity'] = data3.Humidity
data3['specific_humidity'] = relHum2specHum(data3)
data3['Humidity_ice'] = calc_rhi(data3)
data3['WindSpeed'] = data3.WindSpeed
data3['Height'] = data3.Height
#data['Height'] = data.Height - data.Height.min()
#print(data.Temperature)
print(data3)
#data3 = data3.assign_coords({'Time':data3.Temperature_cel.values}).drop('Temperature_cel').rename({'Time':'Temperature_cel'})
#data2 = data2.assign_coords({'Time':data2.Temperature_cel.values}).drop('Temperature_cel').rename({'Time':'Temperature_cel'})
#data2 = data2.reindex_like(data3,method='nearest',tolerance=0.5)
#print(data3,data2)
#quit()

fig,ax = plt.subplots(figsize=(15,5),ncols=3,constrained_layout=True)#,sharey=True)
ax[0].plot(data2.Temperature_cel,data2.Height,lw=2,label='03:02:12 UTC',color='grey')
ax[0].plot(data.Temperature_cel,data.Height,lw=2,label='04:21:41 UTC',color='C3')
ax[0].plot(data3.Temperature_cel,data3.Height,lw=2,label='08:40:20 UTC',color='grey',ls='--')
ax[0].set_ylabel('Height [m]',fontsize=20)
ax[0].set_xlabel('Temperature [°C]',fontsize=20)
ax[0].set_xlim([-60,10])
ax[0].set_ylim([0,10000])
ax[0].set_xticks([-60,-50,-40,-30,-20,-10,0,10])
ax[0].legend(fontsize=16,loc='upper right')

ax[1].plot(data1.Humidity,data1.Temperature_cel,lw=2,color='grey')#,ls='--')
ax[1].plot(data.Humidity,data.Temperature_cel,lw=2,color='C3')
ax[1].plot(data2.Humidity,data2.Temperature_cel,lw=2,color='grey',ls='--')
ax[1].set_xlabel('Rel. humidity over water [%]',fontsize=20)
#ax[1].legend(fontsize=16,loc='center left')
ax[1].set_ylabel('Temperature [°C]',fontsize=20)
ax[1].set_xlim([25,105])
ax[1].set_xticks([25,50,75,100])
ax[1].set_ylim([0,-60])

ax[2].plot(data1.Humidity_ice,data1.Temperature_cel,lw=2,color='grey')#,ls='--')
ax[2].plot(data.Humidity_ice,data.Temperature_cel,lw=2,color='C3')
ax[2].plot(data2.Humidity_ice,data2.Temperature_cel,lw=2,color='grey',ls='--')
ax[2].set_xlabel('Rel. humidity over ice [%]',fontsize=20)
#ax[2].legend(fontsize=16,loc='center left')
ax[2].set_ylabel('Temperature [°C]',fontsize=20)
ax[2].set_xlim([25,135])
ax[2].set_xticks([25,50,75,100,125])
ax[2].set_ylim([0,-60])

for a in ax:
    a.tick_params(which='both',labelsize=18)
    a.grid()

#ax[2].plot(data.WindSpeed,data.Height)
#ax[2].set_xlabel('WindSpeed [m/s]')
#ax[2].grid()
#fig.suptitle('Radiosonde measurements ')#+data.Time[0].dt.strftime('%Y%m%d %H%M%S').values)
#plt.savefig(data.Time[0].dt.strftime('%Y%m%d_%H%M%S').values+'.png')
plt.savefig('plots/atmosphere_before_after.png')
#print(f_name)
plt.show()
quit()
