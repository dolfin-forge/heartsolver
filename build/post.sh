#!/bin/bash -l
#SBATCH -A naiss2024-5-25
#SBATCH -J post_heart
#SBATCH -t 00:15:00
#SBATCH -N 1
#SBATCH -p shared
srun /cfs/klemming/projects/snic/heartsolver/joel/dolfin_post -s iter_0/solution -M iter_0/mesh_file -t vtk -n 9999
