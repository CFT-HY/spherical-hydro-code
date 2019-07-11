#!/bin/bash
#SBATCH -J sph_hydro
#SBATCH -e sph_hydro_%j.txt
#SBATCH -o sph_hydro_%j.txt
#SBATCH -t 4:00:00
#SBATCH --mem-per-cpu=2000M
#SBATCH -n 4
##SBATCH --array=0-9
#SBATCH -p short
#SBATCH --cpus-per-task=1

module load Python
module load matplotlib

# Reset BASH time counter
SECONDS=0

# input from scan-hellas.sh
#n=$1
#n=${SLURM_ARRAY_TASK_ID}
n=9
#dabya=0.0059; path=c
#dabya=0.5; path=d
dabya=0.0059; path=droplet-dabya-0.0059-; a_array=(0.005 0.060 0.115 0.170 0.225 0.280 0.335 0.390 0.445 0.500); C_array=(0.33861 0.68841 0.83681 0.99175 1.16354 1.40381 1.70323 2.10869 2.69950 3.60966); datapath=droplet-dabya-0.0059-0-
#dabya=0.5; path=droplet-dabya-0.5000-; a_array=(0.280 0.335 0.390 0.445 0.500); C_array=(0.08849 0.29591 0.54984 0.90774 1.49281)

L=20000
dt=0.2
steps=100000
Rcrit=12000
int=100

cd ../../../home/evilhone/spherical-hydro-code/run

#readarray -t a_array < log_alphas.txt
alph=${a_array[${n}]}
i=${C_array[${n}]}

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
echo $TN
echo ${alph}

cd ../../../../..
cd /wrk/users/evilhone

mkdir -p ${path}BAG/dimensionful/alph-${alph}-scan
sed "s/Tconst .*/Tconst ${TN}/" \
${path}BAG/dimensionful/alph-0.5-eta-temp \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp0

sed "s/L .*/L ${L}/" \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp0 \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp1
sed "s/dt .*/dt ${dt}/" \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp1 \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp2
#readarray -t C_array < log_etas.txt
sed "s/steps .*/steps ${steps}/" \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp2 \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp3
sed "s/R_critical .*/R_critical ${Rcrit}/" \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp3 \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp4
sed "s/interval .*/interval ${int}/" \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp4 \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp5

#i=${C_array[${SLURM_ARRAY_TASK_ID}-1]}
sed "s/C .*/C ${i}/" \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp5 \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i}

#cd ../../../../..
#cd /wrk/users/evilhone
# echo $pwd
mkdir -p ${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}

../../../home/evilhone/spherical-hydro-code/run/hydro \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i} \
${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}/field.dat
#${datapath}data/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat

python ../../../home/evilhone/spherical-hydro-code/run/extract.py \
${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}/field.dat \
1 ${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}/

ELAPSED="Elapsed: $(($SECONDS / 3600))hrs $((($SECONDS / 60) % 60))min $(($SECONDS % 60))sec"
#echo ${alph} >> timelog.txt
echo ${alph}, ${ELAPSED} >> timelog.txt
mv sph_hydro_${SLURM_JOB_ID}.txt ${datapath}data/alph-${alph}-R-${Rcrit}/eta-${i}/log.txt

#ELAPSED="Elapsed: $(($SECONDS / 3600))hrs $((($SECONDS / 60) % 60))min $(($SECONDS % 60))sec"
#echo ${ELAPSED}
module purge
