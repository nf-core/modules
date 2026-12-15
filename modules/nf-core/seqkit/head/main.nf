// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_HEAD {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastqs: List<Path>,
        seq_count: Integer,
        seqkit_head_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        subset: files("${prefix}_subset_*"),
    )

    script:
    def args = seqkit_head_args ?: ''
    prefix = output_prefix ?: id
    """
    for f in ${fastqs.join(' ')}
    do
        seqkit head \\
            ${args} \\
            --threads ${task.cpus} \\
            -n ${seq_count} \\
            -o "${prefix}_subset_\$(basename \$f)" \\
            \$f
    done
    """

    stub:
    def args = seqkit_head_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    for f in ${fastqs.join(' ')}
    do
        echo '' | gzip > "${prefix}_subset_\$(basename \$f)"
    done
    """
}
