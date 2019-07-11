#!/bin/bash
#SBATCH --job-name=test
#SBATCH -o glog.txt
#SBATCH -c 1
#SBATCH -p test

python plot_droplet.py
