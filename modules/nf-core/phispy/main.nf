// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PHISPY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gbk: Path,
        phispy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        coordinates: file("${prefix}.tsv"),
        gbk: file("${prefix}.gb*"),
        log: file("${prefix}.log"),
        information: file("${prefix}_prophage_information.tsv", optional: true),
        bacteria_fasta: file("${prefix}_bacteria.fasta", optional: true),
        bacteria_gbk: file("${prefix}_bacteria.gbk", optional: true),
        phage_fasta: file("${prefix}_phage.fasta", optional: true),
        phage_gbk: file("${prefix}_phage.gbk", optional: true),
        prophage_gff: file("${prefix}_prophage.gff3", optional: true),
        prophage_tbl: file("${prefix}_prophage.tbl", optional: true),
        prophage_tsv: file("${prefix}_prophage.tsv", optional: true),
    )

    script:
    def args = phispy_args ?: ''
    prefix = output_prefix ?: id
    // Extract GBK file extension, i.e. .gbff, .gbk.gz
    gbk_extension = gbk.name.replaceFirst("\\Q${gbk.simpleName}\\E", '')

    if ("${gbk}" == "${prefix}${gbk_extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    PhiSpy.py \\
        ${args} \\
        --threads ${task.cpus} \\
        -p ${prefix} \\
        -o . \\
        ${gbk}

    mv ${prefix}_prophage_coordinates.tsv ${prefix}.tsv
    mv ${prefix}_${gbk} ${prefix}${gbk_extension}
    mv ${prefix}_phispy.log ${prefix}.log
    """

    stub:
    prefix = output_prefix ?: id
    gbk_extension = gbk.name.replaceFirst("\\Q${gbk.simpleName}\\E", '')
    gbl_create_cmd = gbk_extension.endsWith(".gz") ? 'echo "" | gzip >' : "touch"

    if ("${gbk}" == "${prefix}${gbk_extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.tsv
    ${gbl_create_cmd} ${prefix}${gbk_extension}
    touch ${prefix}.log
    touch ${prefix}_prophage_information.tsv
    touch ${prefix}_bacteria.fasta
    touch ${prefix}_bacteria.gbk
    touch ${prefix}_phage.fasta
    touch ${prefix}_phage.gbk
    touch ${prefix}_prophage.gff3
    touch ${prefix}_prophage.tbl
    touch ${prefix}_prophage.tsv
    """
}
