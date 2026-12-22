#!/bin/bash
#SBATCH --job-name=family_compare
#SBATCH --time=08:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=1
#SBATCH --output=family_compare_%j.log
# add your partition/account if needed, e.g.:
##SBATCH --partition=cpu
##SBATCH --account=cdessim2_default
#
# usage (from the kit folder):  sbatch run_families.sbatch --run <FastOMA run folder> [options]
# (--run: the folder that holds the run; -w <Nextflow work folder> also works; options: bash run_families.sh -h)
# all arguments are passed to run_families.sh; activate your python environment here if needed.
cd "${SLURM_SUBMIT_DIR:-.}"
bash run_families.sh "$@"
