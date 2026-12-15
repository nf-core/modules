// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GFASTATS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: Path,
        agpfile: Path?,
        include_bed: Path?,
        exclude_bed: Path?,
        instructions: Path?,
        out_fmt: String?,
        genome_size: String,
        target: String,
        gfastats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        assembly_summary: file("*.assembly_summary"),
        assembly: file("*.${out_fmt}.gz", optional: true)
    )

    script:
    def args   = gfastats_args ?: ''
    def prefix = output_prefix ?: id
    def agp    = agpfile ? "--agp-to-path ${agpfile}" : ""
    def ibed   = include_bed ? "--include-bed ${include_bed}" : ""
    def ebed   = exclude_bed ? "--exclude-bed ${exclude_bed}" : ""
    def sak    = instructions ? "--swiss-army-knife ${instructions}" : ""
    def output_sequences = out_fmt ? "--out-format ${prefix}.${out_fmt}.gz" : ""
    """
    gfastats \\
        ${assembly} \\
        ${genome_size} \\
        ${target} \\
        ${args} \\
        --threads ${task.cpus} \\
        ${agp} \\
        ${ibed} \\
        ${ebed} \\
        ${sak} \\
        ${output_sequences} \\
        > ${prefix}.assembly_summary
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo | gzip > ${prefix}.${out_fmt}.gz
    touch ${prefix}.assembly_summary
    """
}
