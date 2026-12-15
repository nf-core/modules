// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPSOMATIC {
    tag id
    label 'process_high'

    container "docker.io/google/deepsomatic:1.10.0" // Keep in sync with versions_deepsomatic.

    input:
    record(
        id: String,
        input_normal: Path,
        index_normal: Path,
        input_tumor: Path,
        index_tumor: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        gzi: Path?,
        deepsomatic_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        vcf_tbi: file("${prefix}.vcf.gz.tbi"),
        gvcf: file("${prefix}.g.vcf.gz"),
        gvcf_tbi: file("${prefix}.g.vcf.gz.tbi"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPSOMATIC module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = deepsomatic_args ?: ''
    prefix = output_prefix ?: id
    def regions = intervals ? "--regions=${intervals}" : ""

    """
    run_deepsomatic \\
        --ref=${fasta} \\
        --reads_normal=${input_normal} \\
        --reads_tumor=${input_tumor} \\
        --output_vcf=${prefix}.vcf.gz \\
        --output_gvcf=${prefix}.g.vcf.gz \\
        ${args} \\
        ${regions} \\
        --intermediate_results_dir=tmp \\
        --num_shards=${task.cpus}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPSOMATIC module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    echo "" | gzip > ${prefix}.g.vcf.gz
    touch ${prefix}.g.vcf.gz.tbi
    """
}
