#!/bin/bash -l
#SBATCH -A naiss2024-5-25
#SBATCH -J heartsimulation
#SBATCH -t 24:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=128
#SBATCH -n 128
#SBATCH -e error_file.e
#SBATCH -o output_file.o
#SBATCH -p main
srun -n 128 --ntasks-per-node 128 ./heartsolver -m /cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/patient_directory/mv-pm-collars/LV_MV_chordae_pm-collars.xml -s /cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/patient_directory/mv-pm-collars/MV_PM_pm-collars.xml -b /cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/patient_directory/mv-pm-collars/chordae_pm-collars.xml -a /cfs/klemming/home/j/joelkro/Private/old/repos/heartsolver/patient_directory/mv-pm-collars/PM_pm-collars.xml -p parameters> log_$SLURM_JOB_ID 2>&1
# srun -n 128 --ntasks-per-node 128 ./heartsolver -c iter_0/primal0 -p parameters> log_c_$SLURM_JOB_ID 2>&1
