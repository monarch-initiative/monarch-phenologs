# Running a release on the cluster

This folder is the pipeline that builds a phenologs release from one Monarch KG on Longleaf and uploads it to the
bucket the website reads. One command does both.

## Run a release

```
ssh <onyen>@longleaf.unc.edu
cd /work/users/a/o/ao33/PHENOLOGS_RELEASE

# the newest KG date
curl -s https://data.monarchinitiative.org/monarch-kg/latest/metadata.yaml | grep '^version'

# build that release and publish it
sbatch launcher.sh --kg_version 2026-12-02 --upload
```

An email arrives when the job ends, whether it worked or not. If it worked, the release is listed on the
[website](https://monarch-initiative.github.io/monarch-phenologs/) and nothing else needs doing. KG 2026-03-06 took
just under two hours. Afterwards, `rm -rf work` frees the space.

To look at a release before it is published, leave `--upload` off, check `results/<kg date>/`, then send the same
line with `--upload`. The second launch reuses the build and only uploads.

## Options

| On the sbatch line | With it | Without it |
|---|---|---|
| `--kg_version <date>` | Builds that KG. A date, not `latest`. | The run stops right away and asks for it. |
| `--upload` | Publishes to the public bucket, and the website lists the release right away. | Nothing is published. The release stays in `results/<kg date>/`. |
| `--n_trials 1 --kneighbs 10 --duckdb_memory 4GB` | A proof run, to test that everything works (about 50 minutes). Never with `--upload`. | The release settings in `params.yaml`. |

Any setting in `params.yaml` can be given this way for one run.

## How the files fit together

```
sbatch launcher.sh --kg_version <date> --upload

    launcher.sh     a small job that starts Nextflow and waits for it
    main.nf         the steps, which Nextflow runs as two more jobs:
                      BUILD_RELEASE    python steps 01 to 08, in the image    ->  results/<kg date>/
                      UPLOAD_RELEASE   gcloud, only with --upload             ->  the bucket
```

| File | What it holds | Edit it when |
|---|---|---|
| `launcher.sh` | The job you submit. It starts Nextflow and names the run's `runs/<stamp>/` folder. | The email address changes. |
| `main.nf` | The steps and their order. | A step is added, or its command changes. |
| `params.yaml` | The settings of a release: trials, FDR, neighbors, the bucket. | A setting should change for every run. |
| `nextflow.config` | The cluster side: the image, the cpus, memory and time each job asks for, and the run records. | There is a new image, or a job ran out of time or memory. |

What a run leaves in the release directory:

- `results/<kg date>/` holds the release (`disease/`, `phenotype/`, `releases.json`), plus `species_data/` and
  `phenologs_results/`.
- `runs/<stamp>/` holds everything about one run, and is never overwritten:
  - `params.json` has every setting as the run used it, sbatch line included. It works as a `-params-file`.
  - `trace.txt` has each job's status, time, memory, image and work folder.
  - `nextflow.log` and the job's `.out` and `.err` are the logs. The log's first line is the full command.
  - `report.html` and `timeline.html` are Nextflow's summaries.
  - `main.nf`, `nextflow.config` and `launcher.sh` are copies of the files as that run used them. To see what
    changed between two runs: `diff runs/<stamp>/main.nf runs/<other stamp>/main.nf`.
- `work/` holds Nextflow's working files. It is big, and only needed until the release is published.

## Things to know

- **One release at a time.** Publish a release before building the next one. Each build writes the website's list
  of releases from what is published at that moment, so publishing an older build later drops the newer release
  from the list.
- **Relaunching the same line is safe while `work/` is there.** It continues from what is done: a failed upload
  retries only the upload, and a published release is not uploaded again.
- **After `rm -rf work`, the same line starts over.** It rebuilds, and with `--upload` it uploads again.
- **A proof run overwrites `results/<kg date>/` for that date.**
- **If a job is killed for time or memory,** raise `time` or `memory` for it in `nextflow.config`. `BUILD_RELEASE`
  has 4 h and 256 GB. KG 2026-03-06 took 1 h 20 min and 146 GB.
- **When something fails,** look in `runs/<stamp>/`: the `.err` file and `nextflow.log`. `trace.txt` gives the
  failed job's work folder, where `.command.log` has that step's own output.

## Setup, once

- **The files.** The cluster runs its own copy of the four files. After changing them here, copy them over from
  this folder:

      scp launcher.sh main.nf params.yaml nextflow.config <onyen>@longleaf.unc.edu:/work/users/a/o/ao33/PHENOLOGS_RELEASE/

- **Google login.** The upload uses the cluster's gcloud, with an account that can write to the bucket:

      module load gcloud/571.0.0
      gcloud auth login
      gcloud storage ls gs://data-public-monarchinitiative/phenologs/alpha/      # lists the releases when the login works

- **The image.** `container` in `nextflow.config` is the image file (`.sif`) the python steps run in. New pipeline
  code needs a new one. Build it on GitHub (Actions tab, Build Image, Run workflow, from main); the run's summary
  shows its tag, a date and time such as `2026-10-19-2315`. Then pull it on the cluster and put the new file's path
  in `container`:

      module load apptainer/1.5.0
      apptainer registry login --username <github user> docker://ghcr.io      # once, asks for a GitHub token
      apptainer pull docker://ghcr.io/monarch-initiative/monarch-phenologs:<tag>      # writes monarch-phenologs_<tag>.sif here

  The package is private, so the login needs a GitHub classic personal access token with `read:packages`.
