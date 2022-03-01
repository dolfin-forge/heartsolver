#!/bin/bash -l
#SBATCH -A snic2022-5-23
#SBATCH -J heartsimulation
#SBATCH -t 24:00:00
#SBATCH -n 120
#SBATCH -N 1
#SBATCH -e error_file.e
#SBATCH -o output_file.o
#SBATCH -p main
srun ./heartsolver -m /cfs/klemming/nobackup/c/carmehp/mesh_files/VolumeMesh.xml -s /cfs/klemming/nobackup/c/carmehp/mesh_files/new_papillary_muscles.xml -p /cfs/klemming/nobackup/c/carmehp/heartsolver/build/parameters> log_$SLURM_JOB_ID 2>&1
# srun -n 160 --ntasks-per-node 32 ./heartsolver -c iter_0/primal0 -p parameters> log_c_$SLURM_JOB_ID 2>&1
