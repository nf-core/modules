// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GANON_CLASSIFY {
    tag id
    label 'process_high'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastqs: List<Path>,
        db: Set<Path>,
        ganon_classify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tre: file("*.tre"),
        report: file("*.rep"),
        one: file("*.one", optional: true),
        all: file("*.all", optional: true),
        unc: file("*.unc", optional: true),
        log: file("*.log"),
    )

    script:
    def args = ganon_classify_args ?: ''
    def prefix = output_prefix ?: id
    def input = single_end ? "--single-reads ${fastqs.join(' ')}" : "--paired-reads ${fastqs.join(' ')}"
    """
    dbprefix=\$(find -L . -name '*.*ibf' | sed 's/\\.h\\?ibf\$//')

    ganon \\
        classify \\
        --db-prefix \${dbprefix%%.*ibf} \\
        ${args} \\
        --threads ${task.cpus} \\
        --output-prefix ${prefix} \\
        ${input} \
        2>&1 | tee ${prefix}.log

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tre
    touch ${prefix}.rep
    touch ${prefix}.one
    touch ${prefix}.all
    touch ${prefix}.unc
    touch ${prefix}.log

    """
}
