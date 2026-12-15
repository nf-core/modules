// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEDI_INDEXGENOME {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        gedi_indexgenome_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file(prefix, type: 'dir'),
    )

    script:
    def args = gedi_indexgenome_args ?: ''
    def name = id ?: 'reference'
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}

    # GEDI records -s relative only when the FASTA sits beside the .fi
    cp -L ${fasta} ${prefix}/${fasta.name}

    gedi -e IndexGenome \\
        -s ${prefix}/${fasta.name} \\
        -a ${gtf} \\
        -n ${name} \\
        -f ${prefix} \\
        -o ${prefix}/${name}.oml \\
        -nomapping \\
        -p \\
        ${args}
    """

    stub:
    def name = id ?: 'reference'
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/${name}.oml
    """
}
