// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ART_ILLUMINA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        sequencing_system: String,
        fold_coverage: String,
        read_length: String,
        art_illumina_args: String?,
        gzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*.fq.gz"),
        aln: files("*.aln", optional: true),
        sam: files("*.sam", optional: true),
    )

    script:
    def args = art_illumina_args ?: ''
    def args2 = gzip_args ?: ''
    def prefix = output_prefix ?: id
    """
    art_illumina \\
        -ss ${sequencing_system} \\
        -i ${fasta} \\
        -l ${read_length} \\
        -f ${fold_coverage} \\
        -o ${prefix} \\
        ${args}

    gzip \\
        --no-name \\
        ${args2} \\
        ${prefix}*.fq
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fq.gz
    echo "" | gzip >  ${prefix}1.fq.gz
    echo "" | gzip >  ${prefix}2.fq.gz
    touch ${prefix}.aln
    touch ${prefix}1.aln
    touch ${prefix}2.aln
    touch ${prefix}.sam
    touch ${prefix}1.sam
    touch ${prefix}2.sam
    """
}
