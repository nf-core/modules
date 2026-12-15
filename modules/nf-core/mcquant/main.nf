// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MCQUANT {
    tag id
    label 'process_single'

    container "quay.io/nf-core/quantification:1.5.4"

    input:
    record(
        id: String,
        image: Path,
        mask: Path,
        markerfile: Path,
        mcquant_args: String?
    )

    output:
    record(
        id: id,
        csv: file("*.csv"),
    )

    script:
    def args = mcquant_args ?: ''
    """
    python /app/CommandSingleCellExtraction.py \
        --masks ${mask} \
        --image ${image} \
        --channel_names ${markerfile} \
        --output . \
        ${args}
    """

    stub:
    """
    touch cycif_tonsil_registered_cell.csv
    """
}
