// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METAEUK_EASYPREDICT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        database: Path,
        metaeuk_easypredict_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        faa: file("${prefix}.fas"),
        codon: file("${prefix}.codon.fas"),
        tsv: file("*.tsv"),
        gff: file("*.gff"),
    )

    script:
    def args = metaeuk_easypredict_args ?: ''
    prefix = output_prefix ?: id
    """
    if [ -d ${database} ]; then
        ## if supplying an mmseqs database as a directory, metaeuk requires the basename of the database
        DBBASE=`find ${database}/ -name "*.version" -exec sh -c 'file=\$(basename {}); echo \${file%%.*}' \\;`
        DB=`echo "${database}/\${DBBASE}"`
    else
        DB=${database}
    fi

    metaeuk easy-predict \\
        ${fasta} \\
        \${DB} \\
        ${prefix} \\
        tmp/ \\
        ${args} \\
        --threads ${task.cpus}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.fas
    touch ${prefix}.codon.fas
    touch ${prefix}.headersMap.tsv
    touch ${prefix}.gff
    """
}
