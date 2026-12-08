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

# One directory per run, runs/<stamp>/, never overwritten: params.json, trace.txt, report.html,
# timeline.html, nextflow.log, this job's .out and .err, and the pipeline's files as they were
# for this run. The stamp is taken here so Nextflow's own log can join them: -log is read before
# anything else, and --run_stamp hands the same stamp to nextflow.config and main.nf.
RUN_STAMP=$(date +%Y%m%d_%H%M%S)
# SLURM opened this job's .out and .err beside launcher.sh, before the stamp existed. Moved
# under the run's records they keep filling.
mkdir -p "runs/$RUN_STAMP"
for f in "${SLURM_JOB_NAME:-}-${SLURM_JOB_ID:-}".{out,err}; do
    if [ -e "$f" ]; then mv "$f" "runs/$RUN_STAMP/"; fi
done
# The pipeline's files as this run used them, so a later run can be compared with it
cp main.nf nextflow.config launcher.sh "runs/$RUN_STAMP/"

# -resume reuses what an earlier launch already finished. "$@" is whatever followed launcher.sh
# on the sbatch line, it wins over params.yaml for this run.
nextflow -log "runs/$RUN_STAMP/nextflow.log" run main.nf -params-file params.yaml -resume --run_stamp "$RUN_STAMP" "$@"
