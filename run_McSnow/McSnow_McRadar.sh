#!/bin/bash



# THIS SCRIPT DOES ALL THE WORK: 
#- compiling and running McSnow 
#- run McRadar on the output
#- plot the output of McSNow and PAMTRA
# 

#############
# you might not always need to do all together (McSnow+McRadar+ plotting)
#, so you can give some input arguments to deactivate some of the procedures: e.g. "bash McSnow_McRadar.sh 1 0 0 0 0" will only compile McSnow
#INPUT ARGUMENTS: Boolean (0) dont do (1) do
#$1 RECOMPILE
#$2 RUN MCSNOW
#$3 CREATE NCDF FROM MCSNOW RUN
#$4 RUN McRadar
#$5 DO PLOTTING
#$6 run ncl postskript
#
#TODO: make scattering tables consistent!!!! (oriavg are not the same convention as other scattering table!!! this is not good....)
#TODO check all scattering properties files of aggreagtes, I am getting negative values for some of them
#############
source $HOME/.bashrc

set -e #exit if error occurs

#module load python/3.9-2021.11 # needed to run xarray without mistakes. TODO check regularly if the standard python changes to python 3.9!! 

#TODO:redo calculation with at3, nuclType6 and number of fragments 10,20,30,40

#if cheops is shut down use old folder for tests
export MC=/project/meteo/work/L.Terzi/McSnow_habit/mcsnow/ #foldder of mcsnow
export McR=/project/meteo/work/L.Terzi/McRadar/notebooks/ # folder were my McRadar notebooks are
export MCexp=/project/meteo/work/L.Terzi/McSnowoutput/habit/case_studies/20220206/NewAggsFrag/  # folder where to store output 
export postMcSnowDir=/project/meteo/work/L.Terzi/McSnow_habit/mcsnow/postprocessing/
export cur_dir=$(pwd -P) #current directory
#export LUT_dir=/project/meteo/work/L.Terzi/McRadar/LUT/
export freq=9.6_35.5_94.0 #35.5 #9.6
export scatMode=wobbling #azimuthal_random_orientation #DDA
export selMode=KNeighborsRegressor #KNeighborsRegressor
export n_neighbors=10
#export particle=vonTerzi_plate
export elv=30_90
export beta=0
export beta_std=20
export ori_avg=True
export convolute=True
export singleParticle=False
export attenuation=False
export lutPath=/project/meteo/work/L.Terzi/McRadarTest/LUT/ #scattering/pol-scatt/DDA_dendrites/scattering_properties_all_plate_like_particles.nc
export McRadarfileName="${freq}GHz_output_${scatMode}_${selMode}_n_neigh${n_neighbors}_habitcode_${elv}_oriavg${ori_avg}_beta${beta}_beta_std${beta_std}_convolute${convolute}_attenuation${attenuation}_Nmono_10_testbranch.nc"
#define what this script should do
if [ -z "$1" ]; then
    execwhat="r0Mc0dat2nc0McRad0plot1plotNCL0genTS0"  #recompile, McSnow, create ncdf, McRadar, plot Output, plotNCL output #set 1 to activate and 0 to deactivate one of these steps
else #the following allows the user to define what the script should do by (currently 5) booleans
    execwhat="r"$1"Mc"$2"dat2nc"$3"McRad"$4"plot"$5"plotNCL"$6"genTS"$7
    echo $execwhat
fi
######
# choose setup (testcase)

export McSnow_testcase="habit_case" #"habit_case" #"habit_secondMode" #habit_trajectories
# if second mode and agg from above: in mo_bnd_cond.f90 line 120, 121 set monomer number to two and Vi=m/rho. Otherwise comment these lines out!!!
testcase=$McSnow_testcase
#for testcase in "${McSnow_testcase[@]}"
#do
###########################################################
#loop over different namelist settings 
##########################################################
domTop_array=(8500) #(2700 2500 2300 2100) # change domain top
atmo="2" # 1: idealized profiles; 2: own profiles
ssat_array=(50) # 50 100 200) #(0 10 20 30 40 50)  #supersaturation over ice: [1/1000] -> 1 is 0.001
atmoFileName="radiosondes_juelich_20220206_042141" #042141" #"constant_rel_hum_RHi10" #"radiosondes_juelich_20220206_042141" #"radiosondes_juelich_20220206_042141" #"radiosondes_juelich_20220215_194355"
xi0="50" 
nz="200"
bndtype="2" #0: zero flux, 1: const xi=xi0, 2: xi ~ flux cdf, 3: discrete
timeend="36000" #"36000" #"6000" #"10800"
dt_1dprof="3600" #"10" #"60" #"3600"
#timeend="14400"
#dt_1dprof="1800" 	
	
#aggregation parameters:
agg_array=(3) # 0: no aggregation. 1: Golovin kernel 2: hydrodynamic kernel, 3: new fragmentation from Fabian
stick="2" #sticking efficiency: 0: E_s=1, 1: PK97, 2: Connolly12, 3: 0.5*Connolly12, 4: Markus sticking efficiency, 5: connolly12 with smaller stickeffi if subsaturated
agggeo_array=(5) #1:mD, 2: mitchell, 3: monodependent, 4: fully prognostic aggregates, deterministic mean, 5: fully prognostic aggregates, stochastic, 6: needle-dendrite aggregates, deterministic mean, 7: neede-ldendrite aggregates, stochastic HAS TO BE 1 IN CASE OF HABIT PREDICTION!!! 
am="0.03" # TODO: adapt to follow mD of our dendrites TODO: this is currently not working in McSnow!
bm="2.2"
aa="0.08"
ba="1.9"
sp_kern_sig_array=(0) # 20 30) # 50)
McSnow_geom="2" # 1.constant 2.binary 3.monodep #we need binary here
coll_kern="0" #0:Area, 1:Dmax
habit_ratio=3 # habit ratio for aggregates, 0: "aggregates of needles", 1: aggregates of plates, 0.5: 50/50 mix, 3: prognostic

#depo growth
dep="1" # 0: no diffusion, 1: vapour diffusion
habit="1"
IGF="2"

#- setup of nucleation
iwc_array=(2) # 5 7 10) #2 3) # [1/100000 kg/m3]
ncl_array=(200) # 50 100 500) #(10 20 50) #nucleation rate [10^-4 SP/sm3] #setting a high numer gets expensive (CPU-time and memory!); compensate this by a high multiplicity # in new_aggregate_snowflakes it is now ncl_rate/xi0!! In others it is not divided by xi0
nclmass_array=(4.8) # 10 100 1000) # *10**-13 if using mass distr. change nclmass in 1d_habit # 
nugam_array=(3.5) # 3.5 5 10) #"3.5" #"10" #"3.5" #"3.545"
mugam_array=(3.5) # 3.5 5 10) #"0.5" #"10" #"0.5" #"0.455" 3.5 here makes it much more narrow!!
nrp0_array=(0) # 2 5 7) # 2 3) # number of real particles
nucl_type="6" #nucleation: 0) off 1) constant rate 2) Meyers 5) simple nucleation with 2 layers 6) nucleation in nucleation layer, nclrate dependent on temperature
nh1=4800 # 4800 for simulations 1 and 3, 3000 for simulation 2
nh2=8500
#nh1_array=(1800 2000 2200 2300)
#nh2_array=(3000 3500 4000) # 3500 4000) # 3000
#nhwidth_array=(0) #250 500 750 1000) # half width of layer

#- fragmentation
iceicebreak_fpm2_array=(0) # 0 for no fragmentation, 10 for fragmentation with 10 fragments, which is what we used in the paper.
#iceicebreak_fpm1=0 # default value is 1
iceicebreak_mult=1
sp_frag=1
Dmode_array=(75)
	
for (( i_ssat = 0 ; i_ssat < ${#ssat_array[@]} ; i_ssat++ )); do
	ssat=${ssat_array[$i_ssat]}
	for (( i_ncl = 0 ; i_ncl < ${#ncl_array[@]} ; i_ncl++ )); do
		ncl=${ncl_array[$i_ncl]}
		for (( i_nclmass = 0 ; i_nclmass < ${#nclmass_array[@]} ; i_nclmass++ )); do
			nclmass=${nclmass_array[$i_nclmass]}
			for (( i_domtop = 0 ; i_domtop < ${#domTop_array[@]} ; i_domtop++ )); do
				domTop=${domTop_array[$i_domtop]} 
				for (( i_ice = 0 ; i_ice < ${#iceicebreak_fpm2_array[@]} ; i_ice++ )); do
					iceicebreak_fpm2=${iceicebreak_fpm2_array[$i_ice]}  
					#for (( i_nh = 0 ; i_nh < ${#nhwidth_array[@]} ; i_nh++ )); do
					#	nhwidth=${nhwidth_array[$i_nh]} 
					for (( i_agg = 0 ; i_agg < ${#agg_array[@]} ; i_agg++ )); do
						agg=${agg_array[$i_agg]} 
						for (( i_nu = 0 ; i_nu < ${#nugam_array[@]} ; i_nu++ )); do
							nugam=${nugam_array[$i_nu]} 
							for (( i_mu = 0 ; i_mu < ${#mugam_array[@]} ; i_mu++ )); do
								mugam=${mugam_array[$i_mu]} 
								for (( i_iwc = 0 ; i_iwc < ${#iwc_array[@]} ; i_iwc++ )); do
									iwc=${iwc_array[$i_iwc]} 
									for (( i_nrp = 0 ; i_nrp < ${#nrp0_array[@]} ; i_nrp++ )); do
										nrp0=${nrp0_array[$i_nrp]} 
										for (( i_kern = 0 ; i_kern < ${#sp_kern_sig_array[@]} ; i_kern++ )); do
											sp_kern_sig=${sp_kern_sig_array[$i_kern]}
											for ((i_dmod = 0 ; i_dmod < ${#Dmode_array[@]} ; i_dmod++ )); do
												Dmode=${Dmode_array[$i_dmod]}
												for ((i_agg = 0 ; i_agg < ${#agggeo_array[@]} ; i_agg++ )); do
													agggeo=${agggeo_array[$i_agg]}
													echo "#################"
													echo "analyzing testcase: "$testcase "with ssat=" $ssat ", stick=" $stick ",ncl=," $ncl ",nclmass," $nclmass ",model_setup," $model_setup
													echo "#################"
													export testcase; export McSnow_geom; export model_setup; export switch_off_processes; export nclmass #make them visible for called routines
															
													if [[ "$execwhat" == *r1* ]] ; then #recompile for a change in the model
														echo "############"
														echo "recompiling"
														echo "############"

														cd $MC

														make release_omp #alternative if cheops is shut down
													fi
													#get foldername from current runscript (even when it is not executed
													cd $cur_dir
													#cp McSnow_runscripts/1d_${testcase} $MC/run/1d_${testcase%_*} #McSnow_runscripts/1d_${testcase%_*} $MC/run/1d
													#if [[ $atmo == 2 ]]; then
													#	export atmoFileName="atmoLeonie_nh1${nh1}_nh2${nh2}_ssat${ssat}"
													#	python3 make_atmo_table.py $nh1 $nh2 $ssat $atmoFileName
													#fi
													# here the name of the folder is written into the environment for the other skripts to find
													#echo $testcase
													export experiment=$($MC/run/1d_${testcase%_*} "onlyname" $testcase $domTop $atmo $ssat $atmoFileName $xi0 $nz $bndtype $timeend $dt_1dprof $agg $stick $agggeo $am $bm $aa $ba $sp_kern_sig $coll_kern $habit_ratio $dep $habit $IGF $iwc $ncl $nclmass $nugam $mugam $nrp0 $nh1 $nh2 $nucl_type $iceicebreak_fpm2 $iceicebreak_mult $Dmode $sp_frag)
													echo "analyze experiment:" $experiment
													
													if [ -f "${MCexp}${experiment}.tar.gz" ]; then
														echo "experiment already exists, not rerunning"
													else
																											
													if [[ "$execwhat" == *Mc1* ]] ; then #run McSnow (f.e 1d-model)
														echo "############"
														echo "run McSnow"
														echo "############"
														# if you are running with ssat enhanced in second nucleation layer:
														#atmoFileName="atmoLeonie_nh1${nh1}_nh2${nh2}_ssat${ssat}.txt"
														cd $MC/run 
														
														# here McSnow is run with the setup you specify here.
														./1d_${testcase%_*} "fullrun" $testcase $domTop $atmo $ssat $atmoFileName $xi0 $nz $bndtype $timeend $dt_1dprof $agg $stick $agggeo $am $bm $aa $ba $sp_kern_sig $coll_kern $habit_ratio $dep $habit $IGF $iwc $ncl $nclmass $nugam $mugam $nrp0 $nh1 $nh2 $nucl_type $iceicebreak_fpm2 $iceicebreak_mult $Dmode $sp_frag $MCexp 
														fi

														if [[ "$execwhat" == *dat2nc1* ]] ; then #run McSnow (f.e 1d-model)
															echo "############"
															echo "compiling netcdf file from mass2fr.dat file"
															echo "############"

															cd $cur_dir 
															source /home/l/L.Terzi/standard_python/bin/activate && \
															python3 McSnow_dat2ncdf.py && \
															deactivate       
														fi


														if [[ "$execwhat" == *McRad1* ]] ; then #let McRadar run on output
															echo "############"
															echo "run McRadar"
															echo "############"
															cd $cur_dir
															source /home/l/L.Terzi/standard_python/bin/activate && \
															python3 calc_McRadar_output.py && \
															deactivate
															
														fi
														if [[ "$execwhat" == *plot1* ]] ; then #produce quicklook of McSnow and the corresponding McRadar run
															echo "############"
															echo "plotting"
															echo "############"

															cd $cur_dir
															#python3 plot_PSD.py
															#python3 plotModObs.py
															#python3 plot_agg_kernel.py
															#for (( i_minmax = 0 ; i_minmax < ${#minmax_array[@]} ; i_minmax++ )); do
															#export minmax=${minmax_array[$i_minmax]}
															#source /home/l/L.Terzi/standard_python/bin/activate && \
															#python3 plot_output.py && \# sofar this produces plots of the McRadar moments and spectra, aswell as the aspect ratios in spectral form
															#deactivate
															source /home/l/L.Terzi/standard_python/bin/activate && \
															python3 plot_output.py && \
															deactivate
														fi
														if [[ "$execwhat" == *plotNCL1* ]] ; then #produce quicklook of McSnow and the corresponding McRadar run
															echo "############"
															echo "plotting nclscript"
															echo "############"

															cd $postMcSnowDir
															echo $(pwd -P)
															./ncl_post.sh $MCexp'/'$experiment
															#cd $cur_dir
															#python3 calc_PSD.py
															#cd $McR
															#python3 generate_ts.py
															#rm -v !("filename1"|"filename2")
															#cd ${MCexp}${experiment}
															#tar -czvf ${MCexp}${experiment}.tar.gz ${MCexp}${experiment} && rm -r ${MCexp}${experiment}
															#shopt -s extglob
															#rm -v !("mass2fr.nc"|"atmo.dat"|"gamma_psd_parameters.txt"|"parameters.feather")
														fi
														if [[ "$execwhat" == *genTS1* ]] ; then #produce quicklook of McSnow and the corresponding McRadar run
															echo "############"
															echo "generating ts"
															echo "############"
															cd $McR
															python3 generate_ts.py
															tar -czvf ${MCexp}${experiment}.tar.gz ${MCexp}${experiment} && rm -r ${MCexp}${experiment}
													fi
													fi # for the check if tar.gz already exists!
												done
											done
										done
									done # for nrp0
								done # for iwc
							done # for mu_gam
						done # for nu_gam
					done # for nhwidth
				done #for icebreak
			done #for domTop
		done #for nclmass
	done #for ncl
done #for ssat
#rm $MC/run/1d_${testcase}    
#done #for testcase


cd $MCexp #go back to start directory
#1d_habit_habit1_xi1_nz300_iwc0.01_nugam3.545_mugam0.455_dtc5_nrp1_vt3_coll_kern1_at0_stick2_colleffi1_dt1_bndtype3_ba500_domtop5000._atmo2_RHi105_nucleating_10i_interpPPTrue

