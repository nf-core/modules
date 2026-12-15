// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_SPLIT2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        seqkit_split2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("${prefix}/*"),
    )

    script:
    def args = seqkit_split2_args ?: ''
    prefix = output_prefix ?: id
    if (single_end) {
        """
        seqkit \\
            split2 \\
            ${args} \\
            --threads ${task.cpus} \\
            ${reads.join(' ')} \\
            --out-dir ${prefix}
        """
    }
    else {
        """
        seqkit \\
            split2 \\
            ${args} \\
            --threads ${task.cpus} \\
            --read1 ${reads[0]} \\
            --read2 ${reads[1]} \\
            --out-dir ${prefix}
        """
    }

    stub:
    def args = seqkit_split2_args ?: ''
    prefix = output_prefix ?: id
    if (single_end) {
        """
        echo ${args}

        mkdir -p ${prefix}
        echo '' | gzip > ${prefix}/${reads[0]}
        """
    }
    else {
        """
        echo ${args}

        mkdir -p ${prefix}
        echo '' | gzip > ${prefix}/${reads[0]}
        echo '' | gzip > ${prefix}/${reads[1]}
        """
    }
}
