#!/bin/bash -l
#SBATCH -A naiss2023-5-33
#SBATCH -J heartsimulation
#SBATCH -t 24:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=120
#SBATCH -n 120
#SBATCH -e error_file.e
#SBATCH -o output_file.o
#SBATCH -p main
srun -n 120 --ntasks-per-node 120 ./heartsolver -m /cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/patient_directory/porous/PM_VolumeMesh.xml -s /cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/patient_directory/porous/PM_Solid.xml -p parameters> log_$SLURM_JOB_ID 2>&1
# srun -n 120 --ntasks-per-node 120 ./heartsolver -c iter_0/primal0 -p parameters> log_c_$SLURM_JOB_ID 2>&1
