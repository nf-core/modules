// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SALTSHAKER_CALL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        breakpoint: Path,
        cluster: Path,
        mtfasta: Path,
        flank: String,
        heteroplasmy_limit: String,
        mito_length: String,
        heavy_strand_origin_start: String,
        heavy_strand_origin_end: String,
        light_strand_origin_start: String,
        light_strand_origin_end: String,
        saltshaker_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        call: file("*_call_metadata.tsv"),
    )

    script:
    def args = saltshaker_call_args ?: ''
    def prefix = output_prefix ?: id

    """
    saltshaker call \\
        --prefix ${prefix} \\
        --output-dir . \\
        --reference ${mtfasta} \\
        --cluster ${cluster} \\
        --breakpoint ${breakpoint} \\
        --flank-size ${flank} \\
        --het-limit ${heteroplasmy_limit} \\
        --genome-length ${mito_length} \\
        --ori-h-start ${heavy_strand_origin_start} \\
        --ori-h-end ${heavy_strand_origin_end} \\
        --ori-l-start ${light_strand_origin_start} \\
        --ori-l-end ${light_strand_origin_end} \\
        ${args}
    """

    stub:
    def args = saltshaker_call_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}.saltshaker_call_metadata.tsv
    """
}
