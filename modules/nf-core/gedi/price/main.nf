// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEDI_PRICE {
    tag id
    label 'process_medium'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: Set<Path>,
        bais: Set<Path>,
        index: Path,
        index_id: String?,
        gedi_price_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bams, 'bams/*'
    stageAs bais, 'bams/*'

    output:
    record(
        id: id,
        orfs_tsv: file("${prefix}.orfs.tsv"),
        orfs_cit: file("${prefix}.orfs.cit", optional: true),
        orfs_metadata: file("${prefix}.orfs.cit.metadata.json", optional: true),
        codons_cit: file("${prefix}.codons.cit", optional: true),
        model: file("${prefix}.model", optional: true),
        signal: file("${prefix}.signal.tsv", optional: true),
        param: file("${prefix}.param", optional: true),
    )

    script:
    def args = gedi_price_args ?: ''
    prefix = output_prefix ?: id
    def oml = "${index}/${index_id ?: 'reference'}.oml"
    """
    ls -1 bams/*.bam > price_input.bamlist
    bamlist2cit -n ${task.cpus} -p price_input.bamlist

    # .oml member paths are absolute; repoint them at the staged index
    sed "s|file=\\"[^\\"]*/|file=\\"\$PWD/${index}/|g" ${oml} > ${prefix}.genomic.oml

    gedi -e Price \\
        -reads price_input.bamlist.cit \\
        -genomic ${prefix}.genomic.oml \\
        -prefix ${prefix} \\
        -nthreads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.orfs.tsv
    touch ${prefix}.orfs.cit
    touch ${prefix}.orfs.cit.metadata.json
    touch ${prefix}.codons.cit
    touch ${prefix}.model
    touch ${prefix}.signal.tsv
    touch ${prefix}.param
    """
}
