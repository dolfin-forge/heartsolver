#!/bin/bash -l
#SBATCH -A snic2022-5-23
#SBATCH -J heartsimulation
#SBATCH -t 24:00:00
#SBATCH -N 5
#SBATCH --ntasks-per-node=32
#SBATCH -n 160
#SBATCH -e error_file.e
#SBATCH -o output_file.o
#SBATCH -p main
srun -n 160 --ntasks-per-node 32 ./heartsolver -m /cfs/klemming/nobackup/j/joelkro/repos/heartsolver/patient_directory/v0/VolumeMesh.xml -p parameters> log_$SLURM_JOB_ID 2>&1
# srun -n 160 --ntasks-per-node 32 ./heartsolver -c iter_0/primal0 -p parameters> log_c_$SLURM_JOB_ID 2>&1
