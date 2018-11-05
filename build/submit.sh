#!/bin/bash -l
#SBATCH -A 2018-3-296
#SBATCH -J heartsimulation
#SBATCH -t 24:00:00
#SBATCH -N 5
#SBATCH --ntasks-per-node=32
#SBATCH -n 160
#SBATCH -e error_file.e
#SBATCH -o output_file.o
aprun -n 160 ./heartsolver -m data/VolumeMesh.xml -p parameters> log 2>&1
#aprun -n 160 ./heartsolver -c iter_0/primal0 -p parameters> log 2>&1
