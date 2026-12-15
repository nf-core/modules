// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCIMAP_SPATIALLDA {
    tag id
    label 'process_single'

    container "ghcr.io/schapirolabor/scimap:0.0.6"

    input:
    record(
        id: String,
        phenotyped: Path,
        scimap_spatiallda_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        spatial_lda_output: file("*.csv"),
        composition_plot: file("*.png"),
        motif_location_plot: file("*.html"),
    )

    script:
    def args = scimap_spatiallda_args ?: ''
    def prefix = output_prefix ?: id

    """
    python /scimap/scripts/spatialLDA.py \
        --input ${phenotyped} \
        --output "${prefix}.csv" \
        --neighborhood-composition-plot "${prefix}.png" \
        --motif-locations-plot "${prefix}.html" \
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch "${prefix}.csv"
    touch "${prefix}.png"
    touch "${prefix}.html"
    """
}
