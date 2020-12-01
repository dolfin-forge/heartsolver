#!/bin/bash -l
#SBATCH -A 2020-5-363
#SBATCH -J heartsimulation
#SBATCH -t 24:00:00
#SBATCH -N 4
#SBATCH --ntasks-per-node=32
#SBATCH -n 128
#SBATCH -e error_file.e
#SBATCH -o output_file.o
srun -n 128 --ntasks-per-node 32 ./heartsolver -m data/VolumeMesh.xml -p parameters> log 2>&1
# srun -n 128 --ntasks-per-node 32 ./heartsolver -c iter_0/primal0 -p parameters> log 2>&1
