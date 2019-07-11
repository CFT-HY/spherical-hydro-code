#!/bin/bash
#SBATCH -J sph_hydro
#SBATCH -e sph_hydro_%j.txt
#SBATCH -o sph_hydro_%j.txt
#SBATCH -t 1:00:00
#SBATCH --mem-per-cpu=2000M
#SBATCH -n 2
#SBATCH -c 2
#SBATCH --array=1-41
#SBATCH --gres=gpu:1
#SBATCH -p gpu
#SBATCH --cpus-per-task=1

# module load Python
# module load matplotlib

alph=0.5

readarray -t C_array < ../../../home/evilhone/spherical-hydro-code/run/log_etas.txt

i=${C_array[${SLURM_ARRAY_TASK_ID}-1]}
cd ../../../home/evilhone/spherical-hydro-code/run
sed "s/C .*/C ${i}/" \
aBAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-temp \
> aBAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i}

cd ../../../../..
cd /wrk/users/evilhone
# echo $pwd   
mkdir -p adata/alph-${alph}-BAG-dx-1.0/eta-${i}

../../../home/evilhone/spherical-hydro-code/run/hydro \
../../../home/evilhone/spherical-hydro-code/run/aBAG/dimensionful/alph-${alph}-scan/alph-${alph}-eta-${i} \
adata/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat

python ../../../home/evilhone/spherical-hydro-code/run/extract.py \
adata/alph-${alph}-BAG-dx-1.0/eta-${i}/field.dat \
1 adata/alph-${alph}-BAG-dx-1.0/eta-${i}/ 

mv sph_hydro_${SLURM_JOB_ID}.txt adata/alph-${alph}-BAG-dx-1.0/eta-${i}/log.txt 

