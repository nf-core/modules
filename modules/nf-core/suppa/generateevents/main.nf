// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SUPPA_GENERATEEVENTS {
    tag "${gtf}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        format: String,
        pool_genes: Boolean?,
        event_type: String?,
        boundary: String?,
        threshold: Float?,
        exon_length: Integer?,
        suppa_generateevents_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        events: files("*.{ioe,ioi}"),
        gtf: files("*.gtf", optional: true),
    )

    script:
    def args = suppa_generateevents_args ?: ''
    def prefix = output_prefix ?: id
    def pool_genes_arg = pool_genes ? "--pool-genes" : ''
    def event_type_arg = event_type ? "--event-type ${event_type}" : ''
    def boundary_arg = boundary ? "--boundary ${boundary}" : ''
    def threshold_arg = threshold ? "--threshold ${threshold}" : ''
    def exon_length_arg = exon_length ? "--exon-length ${exon_length}" : ''
    def ioe_args = format == 'ioe' ? [event_type_arg, boundary_arg, threshold_arg, exon_length_arg].join(' ') : ''

    """
    suppa.py \\
        generateEvents \\
        --input-file ${gtf} \\
        --format ${format} \\
        --output-file ${prefix} \\
        ${pool_genes_arg} \\
        ${ioe_args} \\
        ${args}
    """

    stub:
    def args = suppa_generateevents_args ?: ''
    def prefix = output_prefix ?: id
    def gtf_out = format == 'ioe' ? "touch ${prefix}.gtf" : ''
    """
    echo ${args}
    touch ${prefix}.${format}
    ${gtf_out}
    """
}
