#!/bin/bash
#SBATCH --job-name=job_name               # Job name (set this)
#SBATCH --output=logs/job_%j.out          # STDOUT log file
#SBATCH --error=logs/job_%j.err           # STDERR log file
#SBATCH --ntasks=1                        # Number of tasks
#SBATCH --cpus-per-task=4                 # Cores per task (adjust as needed)
#SBATCH --mem=16G                         # Memory (adjust as needed)
#SBATCH --time=02:00:00                   # Time limit (HH:MM:SS)
#SBATCH --partition=standard              # Partition name (adjust to your system)

# Submit from the repository root: main_workflow.r sources classes/*.r and
# reads regulators/human_hugo relative to the working directory. SLURM opens
# the log files above before this script runs, so logs/ must already exist:
#   cd /path/to/PISCES && mkdir -p logs && sbatch submit_my_r_job.slurm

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

# Run from the directory the job was submitted from (the repository root)
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
echo "Running from: $(pwd)"
mkdir -p logs

# Run the workflow (it sets options(future.globals.maxSize) itself)
Rscript main_workflow.r
