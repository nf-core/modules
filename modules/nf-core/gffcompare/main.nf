// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GFFCOMPARE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtfs: List<Path>,
        fasta: Path?,
        fai: Path?,
        reference_gtf: Path?,
        gffcompare_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        annotated_gtf: file("*.annotated.gtf", optional: true),
        combined_gtf: file("*.combined.gtf", optional: true),
        tmap: files("*.tmap", optional: true),
        refmap: files("*.refmap", optional: true),
        loci: file("*.loci"),
        stats: file("*.stats"),
        tracking: file("*.tracking"),
    )

    script:
    def args = gffcompare_args ?: ''
    def prefix = output_prefix ?: id
    def ref_fasta = fasta ? "-s ${fasta}" : ''
    def ref_gtf = reference_gtf ? "-r ${reference_gtf}" : ''
    """
    gffcompare \\
        ${args} \\
        ${ref_fasta} \\
        ${ref_gtf} \\
        -o ${prefix} \\
        ${gtfs.join(' ')}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.annotated.gtf
    touch ${prefix}.combined.gtf
    touch ${prefix}.tmap
    touch ${prefix}.refmap
    touch ${prefix}.loci
    touch ${prefix}.stats
    touch ${prefix}.tracking

    """
}
