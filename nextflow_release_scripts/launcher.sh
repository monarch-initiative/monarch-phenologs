#!/usr/bin/env bash
# rendered from sealed workflow phenologs_release (pipeline phenologs_release) — edit params.yaml / samples.csv, not this file
# The manager job: it submits one job per stage and sample, and does none of the work.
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

set -euo pipefail   # bash strict mode: stop at the first failing command, an unset variable, or a failure inside a pipe

module load apptainer/1.5.0 nextflow/25.04.7

# Nextflow keeps its own files under NXF_HOME, which defaults to $HOME; compute nodes
# may not be able to write there, so it lives inside this directory.
export NXF_HOME="$PWD/.nextflow_home"

# One directory per run, runs/<stamp>/. The stamp is taken here rather than in
# nextflow.config so Nextflow's own log can join the run records: -log is read before
# anything else, and --run_stamp hands the same stamp to nextflow.config and main.nf.
RUN_STAMP=$(date +%Y%m%d_%H%M%S)
# SLURM opened this job's .out and .err beside launcher.sh, before the stamp existed. Moved
# under the run's records they keep filling: a rename leaves an open file in place.
mkdir -p "runs/$RUN_STAMP"
for f in "${SLURM_JOB_NAME:-}-${SLURM_JOB_ID:-}".{out,err}; do
    if [ -e "$f" ]; then mv "$f" "runs/$RUN_STAMP/"; fi
done

# -resume re-runs only the stages whose inputs or parameters changed; drop it for a
# fresh run. Each run leaves its own runs/<timestamp>/ (params.json, samples.csv, trace.txt,
# report.html, timeline.html, nextflow.log, this job's .out and .err), never overwritten.
# "$@" forwards whatever follows launcher.sh on the sbatch line to Nextflow: a value there
# wins over params.yaml for that one run only (sbatch launcher.sh --<param> <value>); to
# change what this directory runs, edit params.yaml.
nextflow -log "runs/$RUN_STAMP/nextflow.log" run main.nf -profile slurm -params-file params.yaml -resume --run_stamp "$RUN_STAMP" "$@"

# Work directories are never cleaned for you. Once the published outputs are where
# you want them:  nextflow clean -f
