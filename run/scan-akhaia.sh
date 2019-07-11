#!/bin/bash
#SBATCH -J sph_hydro
#SBATCH -e sph_hydro_%j.txt
#SBATCH -o sph_hydro_%j.txt
#SBATCH -t 10:00:00
#SBATCH --mem-per-cpu=2000M
#SBATCH -n 10
#SBATCH --array=0-30
#SBATCH -p short
#SBATCH --cpus-per-task=10

#n=${SLURM_ARRAY_TASK_ID}
#n=(0 1 2 3 4 5 6 7 8 9)
chmod 755 scan-alpha.sh
#chmod 755 scan-morea.sh
for n in {0..10}; do
    ./scan-alpha.sh ${n}
    #./scan-morea.sh ${n}
done
#./scan-alpha.sh 0
#./scan-alpha.sh 1


: '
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

mkdir -p cBAG/dimensionful/alph-${alph}-scan
sed "s/Tconst .*/Tconst ${TN}/" \
cBAG/dimensionful/alph-0.5-eta-temp \
> cBAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp

readarray -t C_array < log_etas.txt

i=${C_array[${SLURM_ARRAY_TASK_ID}-1]}
sed "s/C .*/C ${i}/" \
cBAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp \
> cBAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i}

cd ../../../../..
cd /wrk/users/evilhone
# echo $pwd   
mkdir -p cdata/alph-${alph}-BAG-dx-1.0/eta-${i}

../../../home/evilhone/spherical-hydro-code/run/hydro \
../../../home/evilhone/spherical-hydro-code/run/cBAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i} \
cdata/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat

python ../../../home/evilhone/spherical-hydro-code/run/extract.py \
cdata/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat \
1 cdata/alph-${alph}-BAG-dx-1.0/eta-${i}/ 

mv sph_hydro_${SLURM_JOB_ID}.txt cdata/alph-${alph}-BAG-dx-1.0/eta-${i}/log.txt 
'
