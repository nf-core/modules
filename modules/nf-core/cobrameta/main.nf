// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COBRAMETA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        coverage: Path,
        query: Path,
        bam: Path,
        assembler: String,
        mink: Integer,
        maxk: Integer,
        cobrameta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        self_circular: file("${prefix}/COBRA_category_i_self_circular.fasta.gz", optional: true),
        extended_circular: file("${prefix}/COBRA_category_ii-a_extended_circular_unique.fasta.gz", optional: true),
        extended_partial: file("${prefix}/COBRA_category_ii-b_extended_partial_unique.fasta.gz", optional: true),
        extended_failed: file("${prefix}/COBRA_category_ii-c_extended_failed.fasta.gz", optional: true),
        orphan_end: file("${prefix}/COBRA_category_iii_orphan_end.fasta.gz", optional: true),
        all_cobra_assemblies: file("${prefix}/COBRA_all_assemblies.fasta.gz", optional: true),
        joining_summary: file("${prefix}/COBRA_joining_summary.txt"),
        log: file("${prefix}/log")
    )

    script:
    def args = cobrameta_args ?: ''
    prefix = output_prefix ?: id
    """
    cobra-meta \\
        --fasta ${fasta} \\
        --coverage ${coverage} \\
        --query ${query} \\
        --mapping ${bam} \\
        --assembler ${assembler} \\
        --mink ${mink} \\
        --maxk ${maxk} \\
        --threads ${task.cpus} \\
        --output ${prefix} \\
        ${args}

    gzip ${prefix}/*.fasta
    cat ${prefix}/*fasta.gz > ${prefix}/COBRA_all_assemblies.fasta.gz
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    echo "" | gzip > ${prefix}/COBRA_all_assemblies.fasta.gz
    echo "" | gzip > ${prefix}/COBRA_category_i_self_circular.fasta.gz
    echo "" | gzip > ${prefix}/COBRA_category_ii-a_extended_circular_unique.fasta.gz
    echo "" | gzip > ${prefix}/COBRA_category_ii-b_extended_partial_unique.fasta.gz
    echo "" | gzip > ${prefix}/COBRA_category_ii-c_extended_failed.fasta.gz
    echo "" | gzip > ${prefix}/COBRA_category_iii_orphan_end.fasta.gz
    touch ${prefix}/COBRA_joining_summary.txt
    touch ${prefix}/log
    """
}
