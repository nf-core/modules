// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AUTOCYCLER_SUBSAMPLE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        genome_size: String,
        autocycler_subsample_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        subsampled_reads: files("${prefix}/*.fastq.gz"),
    )

    script:
    def args = autocycler_subsample_args ?: ''
    prefix = output_prefix ?: id
    // fix random seed for reproducibility if not specified in command line
    def seed = args ==~ /.*--seed.*/ ? '' : '--seed 42'
    """
    autocycler subsample \\
        ${args} ${seed} \\
        --reads ${reads} \\
        --out_dir ${prefix} \\
        --genome_size ${genome_size}

    gzip ${prefix}/*.fastq
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    echo "" | gzip > ${prefix}/sample_00.fastq.gz
    """
}
