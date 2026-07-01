#!/bin/bash
#SBATCH --job-name=MiMA_sBM_A1_v4_shnot_iceA_ndgcorr       # Job name
#SBATCH --partition=feldl             # queue for job submission
#SBATCH --account=feldl             # queue for job submission
#SBATCH --mail-type=END,FAIL         # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=pochung@ucsc.edu   # Where to send mail
#SBATCH --ntasks=32                  # Number of MPI ranks
#SBATCH --nodes=1                    # Number of nodes
#SBATCH --ntasks-per-node=32         # How many tasks on each node
#SBATCH --time=72:00:00              # Time limit hrs:min:sec
#SBATCH --output=mpi_test_%j.log     # Standard output and error log

pwd; hostname; date

echo "Running program on $SLURM_JOB_NUM_NODES nodes with $SLURM_NTASKS total tasks, with each node getting $SLURM_NTASKS_PER_NODE running on cores."

source $HOME/.bashrc
source $GFDL_BASE/src/extra/env/ucsc-lux-gfortran
source $HOME/Isca/venvs/Isca/bin/activate
export PYTHONPATH=$GFDL_BASE/src/extra/python:$PYTHONPATH

python MiMA_sBM_A1_v4_shnot_iceA_ndgcorr.py

date
