#!/bin/bash
#SBATCH -p test
#SBATCH --job-name=theta
#SBATCH -o oivalivali.txt
#SBATCH -c 1

python ../../../home/evilhone/spherical-hydro-code/run/a_wall_velocity.py
