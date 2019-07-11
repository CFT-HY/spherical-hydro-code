#!/bin/bash
#SBATCH -J sph_hydro
#SBATCH -e aargh.txt
#SBATCH -o sph_hydro_%j.txt
#SBATCH -t 1:00:00
#SBATCH --mem-per-cpu=2000M
#SBATCH -n 1
#SBATCH --array=1-40
#SBATCH -p short
#SBATCH --cpus-per-task=1

module load Python
module load matplotlib

dabya=0.0059

cd ../../../home/evilhone/spherical-hydro-code/run

readarray -t a_array < log_alphas.txt
alph=${a_array[${SLURM_ARRAY_TASK_ID}-1]}

TN='python - << "END"
import numpy as np
#sys.path.insert(0, "../../../home/evilhone/spherical-hydro-code/run/")
import hydro_eos as hye
A = 1./9
l_w = 2.
dgdeg = 106.75*np.pi**2/90*${dabya}
phi_b = 2*np.sqrt(6*dgdeg)/np.sqrt((3-np.sqrt(1-4*A)-12*A)/((1-4*A)*l_w*l_w))
lamb = (1+np.sqrt(1-4*A))*(1+np.sqrt(1-4*A))/(2*phi_b*phi_b*l_w*l_w*(1+np.sqrt(1-4*A)-4*A))
alph = 2*phi_b*lamb/(1+np.sqrt(1-4*A))
gamm = A*alph*alph/lamb
bag = hye.bag_model(gamm, alph, lamb, gdeg)
TN = T_N_bag(${alph},bag)
END'
echo ${TN}
echo ${alph}

mkdir cBAG/dimensionful/alph-${alph}-scan
sed "s/Tconst .*/Tconst ${TN}" \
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
../../../home/evilhone/spherical-hydro-code/run/BAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i} \
cdata/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat

python ../../../home/evilhone/spherical-hydro-code/run/extract.py \
cdata/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat \
1 cdata/alph-${alph}-BAG-dx-1.0/eta-${i}/ 

mv sph_hydro_${SLURM_JOB_ID}.txt cdata/alph-${alph}-BAG-dx-1.0/eta-${i}/log.txt 

