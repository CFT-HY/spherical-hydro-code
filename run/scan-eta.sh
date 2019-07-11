#!/bin/bash
#SBATCH -p test
#SBATCH -t 0:10:00
#SBATCH -J eta
#SBATCH -o valivali.txt
#SBATCH -c 1

module load Python
module load matplotlib
python ../../../home/evilhone/spherical-hydro-code/run/wall_velocity.py

module purge
