// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR_MBIASPARSER {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rastair_mbias_txt: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mbias_processed_pdf: file("*.rastair_mbias_processed.pdf", optional: true),
        mbias_processed_csv: file("*.rastair_mbias_processed.csv"),
        mbias_processed_str: tuple(env('TRIM_OT'), env('TRIM_OB')),
    )

    script:
    def prefix = output_prefix ?: id

    """
    plot_mbias.R --pdf -o ${prefix}.rastair_mbias_processed.pdf ${rastair_mbias_txt} > ${prefix}.rastair_mbias_processed.txt

    parse_mbias.R ${prefix}.rastair_mbias_processed.txt ${prefix}.rastair_mbias_processed.csv
    export TRIM_OT=\$(head -n 1 ${prefix}.rastair_mbias_processed.csv)
    export TRIM_OB=\$(head -n 2 ${prefix}.rastair_mbias_processed.csv | tail -n 1)
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.rastair_mbias_processed.pdf
    touch ${prefix}.rastair_mbias_processed.csv
    export TRIM_OT="0"
    export TRIM_OB="0"
    """
}
