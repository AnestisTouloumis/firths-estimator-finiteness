#!/bin/bash
## SLURM job-array template: one array task per setting.
## Submit one scheme at a time, setting --array to 1-<number of settings>:
##   main 240, sensitivity 240, rare 120, bias_n 60, heavy 120
##   (print them with: Rscript sim_run.R all list)
## Example:  sbatch --array=1-240 --export=SCHEME=main run_slurm.sh
## Adjust the module line, time and memory to your cluster.
#SBATCH --job-name=firth_sim
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x_%A_%a.out

module load R 2>/dev/null || true
cd "$SLURM_SUBMIT_DIR"
mkdir -p logs
Rscript sim_run.R "${SCHEME:-main}" task="$SLURM_ARRAY_TASK_ID"
