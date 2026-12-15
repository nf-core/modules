// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRYCYCLER_SUBSAMPLE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        trycycler_subsample_args: String?,
        gzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        subreads: files("*/*.fastq.gz"),
    )

    script:
    def args = trycycler_subsample_args ?: ''
    def args2 = gzip_args ?: ''
    def prefix = output_prefix ?: id

    """
    trycycler \\
        subsample \\
        ${args} \\
        --reads ${reads} \\
        --threads ${task.cpus} \\
        --out_dir ${prefix}

    gzip ${args2} ${prefix}/*.fastq
    """

    stub:
    def args = trycycler_subsample_args ?: ''
    def prefix = output_prefix ?: id
    // Pull out the count integer from the args string, if provided
    // Otherwise use default value of 12
    def count = args ==~ /(?s).*?--count\s+(\d+)(.*)/ ? args.replaceFirst(/(?s).*?--count\s+(\d+)(.*)/, '$1').toInteger() : 12
    """
    for n in \$(seq ${count}); do
        printf -v i "%02d" \$n
        mkdir -p ${prefix}
        echo "" | gzip > ${prefix}/sample_\${i}.fastq.gz
    done
    """
}
