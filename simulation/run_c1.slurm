#!/bin/bash
#SBATCH --partition=small
#SBATCH --job-name=SurveyDRF_c1
#SBATCH --output=logs/slurm-%A_%a.out
#SBATCH --error=logs/slurm-%A_%a.err
#SBATCH --time=1-20:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --array=1-40%40

module load r/4.4.2
export R_LIBS_USER=$HOME/R/x86_64-pc-linux-gnu-library/4.4.2

# ensure log dir exists
mkdir -p logs


### parameter grid (must match your run.R) ###
LAB="c1" 
N_VEC=(300) # 300 800 2000
TREES_VEC=(10 50 200 500) # 10 50 200 500
SEED_START=42
SEED_END=51
p=5

NN=${#N_VEC[@]}
NT=${#TREES_VEC[@]}
NS=$(( SEED_END - SEED_START + 1 ))

TOTAL=$(( NN * NT * NS ))

# zero-based index
idx=$(( SLURM_ARRAY_TASK_ID - 1 ))

# decode indices
iN=$(( idx / (NT * NS) ))
rem=$(( idx % (NT * NS) ))
iT=$(( rem / NS ))
iS=$(( rem % NS ))

# pick parameters
N=${N_VEC[iN]}
num_trees=${TREES_VEC[iT]}
seed=$(( SEED_START + iS ))

stamp="_N=${N}_nTrees=${num_trees}_seed=${seed}"

# echo for quick lookup inside the .out file
echo "JOB ${SLURM_JOB_ID}, TASK ${SLURM_ARRAY_TASK_ID} → N=${N}, nTrees=${num_trees}, seed=${seed}"


# **skip if .RData already exists for this setting**
#RDATA="./derv/${LAB}_SDRFpred_N=${N}_nTrees=${num_trees}_seed=${seed}.RData"
#if [ -s "$RDATA" ]; then
#  echo "Found non-empty output $RDATA — skipping."
#  exit 0
#fi

# run your R script
Rscript sim_c1.R "${LAB}" "${N}" "${num_trees}" "${seed}" "${p}"
