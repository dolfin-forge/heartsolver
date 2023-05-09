#!/bin/bash -l
#SBATCH -A naiss2023-22-173
#SBATCH -J heartsimulation
#SBATCH -t 04:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=120
#SBATCH -n 120
#SBATCH -e error_file.e
#SBATCH -o output_file.o
#SBATCH -p main
srun -n 120 --ntasks-per-node 120 ./heartsolver -m /cfs/klemming/home/m/marwinh/Private/old/repos/heartsolver/patient_directory/v0_LA/VolumeMesh.xml -p parameters> log_$SLURM_JOB_ID 2>&1
# srun -n 120 --ntasks-per-node 120 ./heartsolver -c iter_0/primal0 -p parameters> log_c_$SLURM_JOB_ID 2>&1
