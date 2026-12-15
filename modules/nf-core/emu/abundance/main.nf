// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EMU_ABUNDANCE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        db: Path,
        emu_abundance_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("${prefix}_rel-abundance.tsv"),
        assignment_report: file("${prefix}_read-assignment-distributions.tsv", optional: true),
        samfile: file("${prefix}_emu_alignments.sam", optional: true),
        unclassified: file("${prefix}_unclassified_mapped.*", optional: true),
        unmapped: file("${prefix}_unmapped.*", optional: true),
    )

    script:
    def args = emu_abundance_args ?: ''
    prefix = output_prefix ?: id
    """
    emu \\
        abundance \\
        ${args} \\
        --threads ${task.cpus} \\
        --db ${db} \\
        --output-basename ${prefix} \\
        ${reads}

    if [ -d results ]; then
        mv results/* .
    fi
    """

    stub:
    def args = emu_abundance_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}
    touch ${prefix}_rel-abundance.tsv
    touch ${prefix}_read-assignment-distributions.tsv
    touch ${prefix}_emu_alignments.sam
    touch ${prefix}_unclassified_mapped.fasta
    touch ${prefix}_unmapped.fasta
    """
}
