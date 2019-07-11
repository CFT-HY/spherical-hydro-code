#!/bin/bash
#SBATCH -p bigmem
#SBATCH -t 1:00:00
#SBATCH -J wall
#SBATCH -o jäkä.txt
#SBATCH -c 1
#SBATCH --mem-per-cpu=4GB

module load Python
module load matplotlib
#python ../../../home/evilhone/spherical-hydro-code/run/plot_wall.py
#python ../../../home/evilhone/spherical-hydro-code/run/plot_field.py
#python ../../../home/evilhone/spherical-hydro-code/run/plot_one.py
python ../../../home/evilhone/spherical-hydro-code/run/plot_r.py
module purge
