// Builds a phenologs release from one Monarch KG and, with --upload, publishes it.
// The settings come from params.yaml, the cluster side (image, cpus, memory, time) from nextflow.config.

nextflow.enable.dsl = 2

// Steps 01 to 08 of python/ in one job, inside the image. 03 to 07 run once per network.
// What is kept lands in results/<kg date>/, where disease/, phenotype/ and releases.json are the release.
// In the commands, \$prd is the shell's own variable and the ${...} ones are filled in by Nextflow.
process BUILD_RELEASE {
    tag "${kg_version}"
    publishDir "results/${kg_version}", mode: 'copy', overwrite: true

    input:
    val kg_version

    output:
    tuple val(kg_version), path('disease'), path('phenotype'), path('releases.json'), emit: release
    path 'species_data'
    path 'phenologs_results'

    script:
    """
    python /app/python/01_download_and_setup.py -p . -gv ${kg_version}
    python /app/python/02_kg_data_extraction.py -p .
    for prd in disease phenotype; do
        python /app/python/03_compute_phenologs_randomized_trials.py -p . -prd \$prd -n ${params.n_trials} -seed ${params.seed} -c ${task.cpus} -taxon_id 9606
        python /app/python/04_compute_phenologs.py -p . -prd \$prd -c ${task.cpus} -taxon_id 9606
        python /app/python/05_compute_phenologs_fdr_data.py -p . -prd \$prd -taxon_id 9606
        python /app/python/06_phenologs_compute_ortholog_to_phenotype_rankings.py -p . -prd \$prd -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -rank_type gene -taxon_id 9606
        python /app/python/phenologs_disease_gene_candidate_rankings.py -p . -prd \$prd -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -taxon_id 9606
        python /app/python/07_build_release.py -p . -prd \$prd -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -c ${task.cpus} -m ${params.duckdb_memory}
    done
    python /app/python/08_update_release_list.py -p .
    mv release/${kg_version}/disease release/${kg_version}/phenotype release/releases.json .
    """
}

// Only with --upload. No image: it runs the cluster's gcloud module (nextflow.config).
// The two networks go up first and releases.json last, so the website never lists a release before its files are there.
// The inputs arrive as links into BUILD_RELEASE's work folder and gcloud skips links, so readlink -f hands it the real paths.
process UPLOAD_RELEASE {
    tag "${kg_version}"

    input:
    tuple val(kg_version), path('disease'), path('phenotype'), path('releases.json')

    script:
    """
    gcloud storage rsync -r \$(readlink -f disease) ${params.bucket}/${kg_version}/disease
    gcloud storage rsync -r \$(readlink -f phenotype) ${params.bucket}/${kg_version}/phenotype
    gcloud storage cp \$(readlink -f releases.json) ${params.bucket}/releases.json
    """
}

workflow {
    // runs/<stamp>/params.json: every setting as this run resolved it, written before any job runs.
    // nextflow.config writes trace.txt, report.html and timeline.html there.
    // The stamp is left out of params.json so the file re-runs as -params-file.
    run_dir = file("runs/${params.run_stamp}")
    run_dir.mkdirs()
    run_dir.resolve('params.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params.findAll { k, v -> k != 'run_stamp' }))
    log.info "run records: runs/${params.run_stamp}/\n"

    // Stops here, before any job is submitted, when the date is missing or is not a date (latest does not work)
    if (!(params.kg_version ==~ /\d{4}-\d{2}-\d{2}/))
        error "Give the KG date to build: sbatch launcher.sh --kg_version 2026-12-02"

    BUILD_RELEASE(params.kg_version)
    if (params.upload)
        UPLOAD_RELEASE(BUILD_RELEASE.out.release)
}
