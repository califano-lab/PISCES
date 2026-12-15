#!/bin/bash
#SBATCH --job-name=job_name               # Job name (set this)
#SBATCH --output=logs/job_%j.out          # STDOUT log file
#SBATCH --error=logs/job_%j.err           # STDERR log file
#SBATCH --ntasks=1                        # Number of tasks
#SBATCH --cpus-per-task=4                 # Cores per task (adjust as needed)
#SBATCH --mem=16G                         # Memory (adjust as needed)
#SBATCH --time=02:00:00                   # Time limit (HH:MM:SS)
#SBATCH --partition=standard              # Partition name (adjust to your system)

# Runs my_workflow.R, your edited copy of the PISCES workflow script
# (system.file("scripts", "main_workflow.R", package = "PISCES")), from the
# directory this job is submitted from; PISCES must be installed in r-env.
# SLURM opens the log files above before this script runs, so logs/ must
# already exist:
#   cd /path/to/project && mkdir -p logs && sbatch submit_my_r_job.slurm

# Load Conda (adjust if using a module system instead)
# Uncomment the appropriate one for your system

# Option 1: Conda via system path
# source /path/to/conda/etc/profile.d/conda.sh

# Option 2: Conda via module (example)
# module load anaconda/2023.03

# Activate r-env environment
conda activate r-env

# Optional sanity check
echo "Running R version:"
which Rscript
Rscript --version

# Run from the directory the job was submitted from
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
echo "Running from: $(pwd)"
mkdir -p logs

# Run the workflow (it sets options(future.globals.maxSize) itself)
Rscript my_workflow.R
