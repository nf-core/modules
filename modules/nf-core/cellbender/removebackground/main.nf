// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLBENDER_REMOVEBACKGROUND {
    tag id
    label 'process_medium'
    label 'process_long'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        h5ad: Path,
        cellbender_removebackground_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        h5: file("${prefix}.h5"),
        filtered_h5: file("${prefix}_filtered.h5"),
        posterior_h5: file("${prefix}_posterior.h5"),
        barcodes: file("${prefix}_cell_barcodes.csv"),
        metrics: file("${prefix}_metrics.csv"),
        report: file("${prefix}_report.html", optional: true),
        pdf: file("${prefix}.pdf"),
        log: file("${prefix}.log"),
        checkpoint: file("ckpt.tar.gz"),
    )

    script:
    prefix = output_prefix ?: id
    def args = cellbender_removebackground_args ?: ""
    def use_gpu = task.accelerator ? "--cuda" : ""
    """
    TMPDIR=. cellbender remove-background \
        ${args} \
        --cpu-threads ${task.cpus} \
        ${use_gpu} \
        --input ${h5ad} \
        --output ${prefix}.h5
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.h5"
    touch "${prefix}_filtered.h5"
    touch "${prefix}_posterior.h5"
    touch "${prefix}_cell_barcodes.csv"
    touch "${prefix}_metrics.csv"
    touch "${prefix}_report.html"
    touch "${prefix}.pdf"
    touch "${prefix}.log"
    echo "" | gzip > ckpt.tar.gz
    """
}
