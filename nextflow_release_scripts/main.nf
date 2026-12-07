// rendered from sealed workflow phenologs_release (pipeline phenologs_release) — edit params.yaml / samples.csv, not this file
// 2 stage(s) over 17 how-to command(s), each stage run once per samples.csv row; every process runs its sealed command(s) with the placeholders bound.
// UPLOAD_RELEASE (the upload to the bucket) was added by hand afterwards, it is not part of the sealed workflow.

nextflow.enable.dsl = 2

// KG_VERSION — a value; a literal; format value; the Monarch KG release to build, a release date (2026-03-06): what 01 downloads and the name of the release; used by NAME_RELEASE.
// The default is what the sealed run was validated with.
params.kg_version = '2026-03-06'
// KG_DATE — looked up at run time: the first line of kg_version.txt as NAME_RELEASE writes it (${meta.kg_date}); it names the sample, results/<sample>/, and is not a parameter.
// N_TRIALS — a value; a literal; format value; random trials for the FDR null: 1000 for a release, 1 for a proof; used by BUILD_RELEASE.
// The default is what the sealed run was validated with.
params.n_trials = 1
// SEED — a value; a literal; format value; seed of the random trials: 1 for a release; used by BUILD_RELEASE.
// The default is what the sealed run was validated with.
params.seed = 1
// FDR — a value; a literal; format value; false discovery rate of the phenologs the rankings use: 0.05; used by BUILD_RELEASE.
// The default is what the sealed run was validated with.
params.fdr = '0.05'
// KNEIGHBS — a value; a literal; format value; nearest phenologs per term in the rankings: 1000 for a release, 10 for a proof; used by BUILD_RELEASE.
// The default is what the sealed run was validated with.
params.kneighbs = 10
// RANK_METRIC — a value; a literal; format value; ranking metric: hg (hypergeometric); used by BUILD_RELEASE.
// The default is what the sealed run was validated with.
params.rank_metric = 'hg'
// DUCKDB_MEMORY — a value; a literal; format value; memory DuckDB may use building the release tables (07): 4GB for a proof, 64GB on a 256 GB node; used by BUILD_RELEASE.
// The default is what the sealed run was validated with.
params.duckdb_memory = '4GB'
// The samplesheet: one row per sample, columns sample.
params.samplesheet = 'samples.csv'
// Where published outputs land, one directory per sample, shared by every stage.
params.outdir = 'results'
// How outputs are published: copy, or link (a hard link, so no second copy on disk; results/ and work/ must share a filesystem).
params.publish_dir_mode = 'copy'
// UPLOAD — true or false; true uploads the release to BUCKET once it is built (sbatch launcher.sh --upload); used by UPLOAD_RELEASE.
// Off unless asked for, so a proof run never replaces what is published.
params.upload = false
// BUCKET — a value; where releases are published: <bucket>/<kg date>/disease/, <bucket>/<kg date>/phenotype/ and <bucket>/releases.json; used by UPLOAD_RELEASE.
params.bucket = 'gs://data-public-monarchinitiative/phenologs/alpha'

// declared(name, results): whether a file a stage wrote is one of the results it publishes;
// `results` are the output block's own names, a glob where the sealed run named the file per row.
def declared(String name, List results) {
    results.any { r ->
        if (r.toString() == name) return true
        try { return java.nio.file.FileSystems.getDefault().getPathMatcher("glob:${r}").matches(java.nio.file.Path.of(name)) }
        catch (java.util.regex.PatternSyntaxException e) { return false }   // a name, not a glob
    }
}

// stage 1 of 2 · echo · image sha256:05de472c32557ae58c2a8c0e1d12b0e0333b70b8627ba8c00f1c11ad7c03ce37 · derived from sealed step(s) [1]
// measured on 1 sealed step on the workflow's test data: wall 1.06 s · peak RSS 0 MB · max CPU 0% (not_authoritative) — a measurement, never the request
process NAME_RELEASE {
    tag { meta.sample }

    input:
    val(meta)

    output:
    tuple val(meta), path('kg_version.txt'), emit: kg_version_txt

    script:
    """
    echo ${params.kg_version} > kg_version.txt
    """
}

// stage 2 of 2 · python · image sha256:05de472c32557ae58c2a8c0e1d12b0e0333b70b8627ba8c00f1c11ad7c03ce37 · derived from sealed step(s) [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17]
// measured on 16 sealed steps on the workflow's test data: wall 464.22 s · peak RSS 7342.1 MB · max CPU 463% (not_authoritative) — a measurement, never the request
// This stage names the output directory bare (`.` below): every artifact an earlier stage wrote is staged into its work dir, as the sealed run had them.
process BUILD_RELEASE {
    tag { meta.sample }
    publishDir { "${params.outdir}/${meta.sample}" }, mode: params.publish_dir_mode, overwrite: true,
        saveAs: { f -> declared(f, ['species_data', 'phenologs_results', 'release', 'disease', 'phenotype', 'releases.json']) ? f : null }

    input:
    val(meta)

    output:
    tuple val(meta), path('monarch_kg'), emit: monarch_kg
    tuple val(meta), path('species_data'), emit: species_data
    tuple val(meta), path('random_trials'), emit: random_trials
    tuple val(meta), path('phenologs_results'), emit: phenologs_results
    tuple val(meta), path('release'), emit: release
    tuple val(meta), path('disease'), emit: disease
    tuple val(meta), path('phenotype'), emit: phenotype
    tuple val(meta), path('releases.json'), emit: releases_json

    script:
    """
    python /app/python/01_download_and_setup.py -p . -gv ${meta.kg_date}
    python /app/python/02_kg_data_extraction.py -p .
    python /app/python/03_compute_phenologs_randomized_trials.py -p . -prd disease -n ${params.n_trials} -seed ${params.seed} -c ${task.cpus} -taxon_id 9606
    python /app/python/04_compute_phenologs.py -p . -prd disease -c ${task.cpus} -taxon_id 9606
    python /app/python/05_compute_phenologs_fdr_data.py -p . -prd disease -taxon_id 9606
    python /app/python/06_phenologs_compute_ortholog_to_phenotype_rankings.py -p . -prd disease -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -rank_type gene -taxon_id 9606
    python /app/python/phenologs_disease_gene_candidate_rankings.py -p . -prd disease -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -taxon_id 9606
    python /app/python/07_build_release.py -p . -prd disease -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -c ${task.cpus} -m ${params.duckdb_memory}
    python /app/python/03_compute_phenologs_randomized_trials.py -p . -prd phenotype -n ${params.n_trials} -seed ${params.seed} -c ${task.cpus} -taxon_id 9606
    python /app/python/04_compute_phenologs.py -p . -prd phenotype -c ${task.cpus} -taxon_id 9606
    python /app/python/05_compute_phenologs_fdr_data.py -p . -prd phenotype -taxon_id 9606
    python /app/python/06_phenologs_compute_ortholog_to_phenotype_rankings.py -p . -prd phenotype -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -rank_type gene -taxon_id 9606
    python /app/python/phenologs_disease_gene_candidate_rankings.py -p . -prd phenotype -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -taxon_id 9606
    python /app/python/07_build_release.py -p . -prd phenotype -fdr ${params.fdr} -kneighbs ${params.kneighbs} -rank_metric ${params.rank_metric} -c ${task.cpus} -m ${params.duckdb_memory}
    python /app/python/08_update_release_list.py -p .
    mv release/${meta.kg_date}/disease release/${meta.kg_date}/phenotype release/releases.json .
    """
}

// the upload · gcloud · no image, the cluster's gcloud module (nextflow.config) · added by hand, runs only with --upload
// The two networks go up first and releases.json last, so the website never lists a release before its files are there.
// The inputs arrive as links into BUILD_RELEASE's work folder and gcloud skips links, so readlink -f hands it the real paths.
process UPLOAD_RELEASE {
    tag { meta.sample }

    input:
    tuple val(meta), path('disease'), path('phenotype'), path('releases.json')

    script:
    """
    gcloud storage rsync -r \$(readlink -f disease) ${params.bucket}/${meta.kg_date}/disease
    gcloud storage rsync -r \$(readlink -f phenotype) ${params.bucket}/${meta.kg_date}/phenotype
    gcloud storage cp \$(readlink -f releases.json) ${params.bucket}/releases.json
    """
}

workflow {
    if (workflow.profile.tokenize(',').contains('slurm') && !workflow.container)
        error "nextflow.config, profile slurm: process.container is empty; set it to the .sif built from image sha256:05de472c32557ae58c2a8c0e1d12b0e0333b70b8627ba8c00f1c11ad7c03ce37"
    // runs/<stamp>/: every param as resolved and the samplesheet as read, written before
    // any task runs; nextflow.config writes trace.txt, report.html and timeline.html there.
    // The stamp is left out of params.json so the file re-runs as -params-file.
    run_dir = file("runs/${params.run_stamp}")
    run_dir.mkdirs()
    file(params.samplesheet, checkIfExists: true).copyTo(run_dir.resolve('samples.csv'))
    run_dir.resolve('params.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params.findAll { k, v -> k != 'run_stamp' }))
    log.info "run records: runs/${params.run_stamp}/\n"

    rows = channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { r -> [sample: r.sample] }   // one meta per samples.csv row

    NAME_RELEASE(rows)
    // the sample's name and KG_DATE: the first line of kg_version.txt as NAME_RELEASE wrote it;
    // every later stage runs under that name, and results/ is named by it
    rows_named = NAME_RELEASE.out.kg_version_txt
        .map { meta, f -> def v = f.text.readLines()[0]?.trim() ?: ''; if (!(v ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/)) error "NAME_RELEASE wrote '${v}' to kg_version.txt, which cannot name results/<sample>/"; meta + [sample: v, kg_date: v] }
    BUILD_RELEASE(rows_named)
    if (params.upload)
        UPLOAD_RELEASE(BUILD_RELEASE.out.disease.join(BUILD_RELEASE.out.phenotype).join(BUILD_RELEASE.out.releases_json))
}
