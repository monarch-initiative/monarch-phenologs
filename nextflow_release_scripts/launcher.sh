#!/usr/bin/env bash
# The job to submit:  sbatch launcher.sh --kg_version <kg date> [--upload]
# It only starts Nextflow, which submits the build and the upload as their own jobs and waits for them.
#SBATCH --job-name=phenologs_release
#SBATCH --time=2-00:00:00
#SBATCH --mem=4G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=aaron@tislab.org

set -euo pipefail   # stop at the first failing command, an unset variable, or a failure inside a pipe

module load apptainer/1.5.0 nextflow/25.04.7

# Nextflow keeps its own files under NXF_HOME, which defaults to $HOME; compute nodes
# may not be able to write there, so it lives inside this directory.
export NXF_HOME="$PWD/.nextflow_home"

# Each run keeps its records in runs/<stamp>/: this job's .out and .err (SLURM opened them here,
# before the stamp existed), the command and settings it ran with, and Nextflow's log, trace and reports.
RUN_STAMP=$(date +%Y%m%d_%H%M%S)
mkdir -p "runs/$RUN_STAMP"
for f in "${SLURM_JOB_NAME:-}-${SLURM_JOB_ID:-}".{out,err}; do
    if [ -e "$f" ]; then mv "$f" "runs/$RUN_STAMP/"; fi
done
echo "sbatch launcher.sh $*" > "runs/$RUN_STAMP/command.txt"
cp params.yaml "runs/$RUN_STAMP/"

# -resume reuses what an earlier launch already finished. "$@" is whatever followed launcher.sh
# on the sbatch line, it wins over params.yaml for this run.
nextflow -log "runs/$RUN_STAMP/nextflow.log" run main.nf -params-file params.yaml -resume \
    -with-trace "runs/$RUN_STAMP/trace.txt" -with-report "runs/$RUN_STAMP/report.html" \
    -with-timeline "runs/$RUN_STAMP/timeline.html" "$@"
