#!/bin/bash
#SBATCH -J sph_hydro
#SBATCH -e sph_hydro_%j.txt
#SBATCH -o sph_hydro_%j.txt
#SBATCH -t 1:00:00
#SBATCH --mem-per-cpu=2G
#SBATCH -p short

module load Python
module load matplotlib

# Reset BASH time counter
SECONDS=0

# alpha index
n=2
# Rb(0) index: using the smallest one
m=0

dabya=0.0059
# start of the path to the input file ->
# ${path}BAG/dimensionful/alph-0.5-eta-temp 
path=droplet-dabya-${dabya}-

# arrays of alphas and corresponding etas, s.t. v_w = 0.44
# the alphas for which things explode are [0.115 ... 0.335]
a_array=(0.005 0.060 0.115 0.170 0.225 0.280 0.335 0.390 0.445 0.500)
C_array=(0.33861 0.68841 0.83681 0.99175 1.16354 1.40381 1.70323 2.10869 2.69950 3.60966)
# array of different Rb(0):s
rb=(2000 3000 4000 5000 6000 7000 8000 9000 10000 11000)

# simulation speficications
# should fulfill L*dx = steps*dt
# with this size takes approx. 2 minutes to run
L=10000
dt=0.1
dx=0.5
steps=50000

alph=${a_array[${n}]}
i=${C_array[${n}]}
Rcrit=$((${L}-${rb[${m}]}))
int=100
cav=0.0

# start of the path to which the data will be saved
datapath=droplet-dabya-${dabya}-small-

# move to a directory that includes hydro_eos.py
# can be removed if is in the same location as everything else
# could be for example */spherical-hydro-code/run
# in that case there's no need to move back after calculating TN
cd ../../../proj/evilhone/droplet

# calculate nucleation temperature
TN=`python - ${alph} ${dabya} << "END"

import sys
import numpy as np
import hydro_eos as hye

def T_N_bag(strength,bag_mod):
    C=bag_mod.strength_theta(1)
    return np.power(strength/C,-1/4.)

alpha = float(sys.argv[1])
dabya = float(sys.argv[2])
A = 1./9
l_w = 2.
gdeg = np.pi**2/90 * 106.75
dgdeg = gdeg*dabya
phi_b = 2*np.sqrt(6*dgdeg)/np.sqrt((3-np.sqrt(1-4*A)-12*A)/((1-4*A)*l_w*l_w))
lamb = (1+np.sqrt(1-4*A))*(1+np.sqrt(1-4*A))/(2*phi_b*phi_b*l_w*l_w*(1+np.sqrt(1-4*A)-4*A))
alph = 2*phi_b*lamb/(1+np.sqrt(1-4*A))
gamm = A*alph*alph/lamb
bag = hye.bag_model(gamm, alph, lamb, gdeg)
TN = T_N_bag(alpha,bag)
print(TN)

END`

# move to a directory where the data will be stored
# must be modified or removed
cd ../../../../..
cd /wrk/users/evilhone

# create a directory for the new input files
mkdir -p ${path}BAG/dimensionful/alph-${alph}-scan

# access the initial input file
# replace the parameters, create new input file
sed "s/dx .*/dx ${dx}/
s/L .*/L ${L}/
s/dt .*/dt ${dt}/
s/steps .*/steps ${steps}/
s/Tconst .*/Tconst ${TN}/
s/R_critical .*/R_critical ${Rcrit}/
s/interval .*/interval ${int}/
s/Cav .*/Cav ${cav}/
s/C .*/C ${i}/" \
${path}BAG/dimensionful/alph-0.5-eta-temp \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-Rc-${Rcrit}-eta-${i}

# the input file is now ready to be used
# make a directory for the data storage
mkdir -p ${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}-cav-${cav}

# run the simulation: hydro input output
../../../home/evilhone/spherical-hydro-code/run/hydro \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-Rc-${Rcrit}-eta-${i} \
${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}-cav-${cav}/field.dat

# extract the data: extract input interval location
python ../../../home/evilhone/spherical-hydro-code/run/extract.py \
${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}-cav-${cav}/field.dat \
1 ${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}-cav-${cav}/

# print the elapsed time to a log file
ELAPSED="Elapsed: $(($SECONDS / 3600))hrs $((($SECONDS / 60) % 60))min $(($SECONDS % 60))sec"
echo ${alph}, ${ELAPSED} >> timelog.txt

# move the output file to the data directory
mv sph_hydro_${SLURM_JOB_ID}.txt ${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}-cav-${cav}/log.txt

# clean up
module purge
