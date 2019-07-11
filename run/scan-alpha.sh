#!/bin/bash
#SBATCH -J sph_hydro
#SBATCH -e sph_hydro_%j.txt
#SBATCH -o sph_hydro_%j.txt
#SBATCH -t 1:00:00
#SBATCH --mem-per-cpu=2000M
#SBATCH -n 1
#SBATCH --array=0-30 
#SBATCH -p short
#SBATCH --cpus-per-task=1

module load Python
module load matplotlib

n=$1
#dabya=0.0059; path=c
dabya=0.5; path=d

cd ../../../home/evilhone/spherical-hydro-code/run

readarray -t a_array < log_alphas.txt
alph=${a_array[${n}]}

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

mkdir -p ${path}BAG/dimensionful/alph-${alph}-scan
sed "s/Tconst .*/Tconst ${TN}/" \
${path}BAG/dimensionful/alph-0.5-eta-temp \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp

readarray -t C_array < log_etas.txt

i=${C_array[${SLURM_ARRAY_TASK_ID}-1]}
sed "s/C .*/C ${i}/" \
${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp \
> ${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i}

cd ../../../../..
cd /wrk/users/evilhone
# echo $pwd   
mkdir -p ${path}data/alph-${alph}-BAG-dx-1.0/eta-${i}

../../../home/evilhone/spherical-hydro-code/run/hydro \
../../../home/evilhone/spherical-hydro-code/run/${path}BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i} \
${path}data/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat

python ../../../home/evilhone/spherical-hydro-code/run/extract.py \
${path}data/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat \
1 ${path}data/alph-${alph}-BAG-dx-1.0/eta-${i}/ 

mv sph_hydro_${SLURM_JOB_ID}.txt ${path}data/alph-${alph}-BAG-dx-1.0/eta-${i}/log.txt 

module purge
