// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAKTA_BAKTA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        proteins: List<Path>?,
        prodigal_tf: List<Path>?,
        regions: Path?,
        hmms: Path?,
        bakta_bakta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        embl: file("${prefix}.embl"),
        faa: file("${prefix}.faa"),
        ffn: file("${prefix}.ffn"),
        fna: file("${prefix}.fna"),
        gbff: file("${prefix}.gbff"),
        gff: file("${prefix}.gff3"),
        hypotheticals_tsv: file("${prefix}.hypotheticals.tsv"),
        hypotheticals_faa: file("${prefix}.hypotheticals.faa"),
        tsv: file("${prefix}.tsv"),
        txt: file("${prefix}.txt"),
        json: file("${prefix}.json"),
    )

    script:
    def args = bakta_bakta_args ?: ''
    prefix = output_prefix ?: id
    def proteins_opt = proteins ? "--proteins ${proteins[0]}" : ""
    def prodigal_tf_opt = prodigal_tf ? "--prodigal-tf ${prodigal_tf[0]}" : ""
    def regions_opt = regions ? "--regions ${regions}" : ""
    def hmms_opt = hmms ? "--hmms ${hmms}" : ""

    """
    ## Fake home due to fontconfig 'no writeable cache directory' issue
    mkdir nxf_home
    export HOME=\$PWD/nxf_home

    bakta \\
        ${fasta} \\
        ${args} \\
        --threads ${task.cpus} \\
        --prefix ${prefix} \\
        ${proteins_opt} \\
        ${prodigal_tf_opt} \\
        ${regions_opt} \\
        ${hmms_opt} \\
        --db ${db}
    """

    stub:
    prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    export FONTCONFIG_PATH=\$PWD/.fontconfig
    export XDG_CACHE_HOME=\$PWD/.cache
    mkdir .fontconfig .cache
    mkdir nxf_home
    export HOME=\$PWD/nxf_home

    touch ${prefix}.embl
    touch ${prefix}.faa
    touch ${prefix}.ffn
    touch ${prefix}.fna
    touch ${prefix}.gbff
    touch ${prefix}.gff3
    touch ${prefix}.hypotheticals.tsv
    touch ${prefix}.hypotheticals.faa
    touch ${prefix}.tsv
    touch ${prefix}.txt
    touch ${prefix}.json
    """
}
