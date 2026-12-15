// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_RUNALL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fasta: Path?,
        fai: Path,
        dict: Path,
        index: Set<Path>?,
        library: String,
        start_from: String,
        stop_after: String,
        fgumi_runall_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
    )

    script:
    def args = fgumi_runall_args ?: ''
    prefix = output_prefix ?: id
    def input = start_from == 'extract'
        ? "--extract::inputs ${reads.join(' ')} --extract::sample ${id} --extract::library ${library}"
        : "--input ${reads.join(' ')}"
    if (reads.join(' ') == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    // The aligner reads its index from the `--ref` path, so the FASTA and the index must share one prefix
    def link_reference = index
        ? """
        # The index is a directory or a list of files: search the work directory, as bwamem3/mem does
        INDEX=`find -L ./ -name "*.amb" ! -name "*.meth.amb" | sed 's/\\.amb\$//'`
        REF=reference/`basename \$INDEX`
        mkdir reference
        for file in \$INDEX.*; do ln -s `realpath \$file` reference/; done
        ln -sf `realpath ${fasta}` \$REF
        ln -sf `realpath ${fai}` \$REF.fai
        ln -sf `realpath ${dict}` \$REF.dict
        """.stripIndent()
        : "REF=${fasta}"
    def reference = fasta ? "--ref \$REF" : ''
    """
    ${link_reference}

    fgumi runall \\
        --start-from ${start_from} \\
        --stop-after ${stop_after} \\
        ${input} \\
        ${reference} \\
        --output ${prefix}.bam \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
