// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BASES2FASTQ {
    tag id
    label 'process_high'

    container "docker.io/elembio/bases2fastq:2.3.0"

    input:
    record(
        id: String,
        run_manifest: Path?,
        run_dir: Path,
        bases2fastq_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs run_dir, 'input_dir'

    output:
    record(
        id: id,
        sample_fastq: files("${prefix}/Samples/**/*_R*.fastq.gz"),
        sample_json: file("${prefix}/Samples/**/*_stats.json"),
        qc_report: file("${prefix}/*_QC.html"),
        multiqc_report: file("${prefix}/multiqc_report.html", optional: true),
        run_stats: file("${prefix}/RunStats.json"),
        generated_run_manifest: file("${prefix}/RunManifest.json"),
        metrics: file("${prefix}/Metrics.csv"),
        unassigned: file("${prefix}/UnassignedSequences.csv"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("BASES2FASTQ module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = bases2fastq_args ?: ''
    prefix = output_prefix ?: id
    def runManifest = run_manifest ? "-r ${run_manifest}" : ""
    """
    bases2fastq \\
        -p ${task.cpus} \\
        ${runManifest} \\
        ${args} \\
        ${run_dir} \\
        ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/Samples/DefaultSample

    touch ${prefix}/Metrics.csv
    touch ${prefix}/RunManifest.json
    touch ${prefix}/UnassignedSequences.csv
    echo | gzip > ${prefix}/Samples/DefaultSample/DefaultSample_R1.fastq.gz
    echo | gzip > ${prefix}/Samples/DefaultSample/DefaultSample_R2.fastq.gz
    touch ${prefix}/Bases2Fastq-Sim_QC.html
    touch ${prefix}/multiqc_report.html
    touch ${prefix}/RunStats.json
    touch ${prefix}/Samples/DefaultSample/DefaultSample_stats.json
    """
}
