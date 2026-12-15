// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NEXTCLADE_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        dataset: Path,
        nextclade_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: file("${prefix}.csv", optional: true),
        csv_errors: file("${prefix}.errors.csv", optional: true),
        csv_insertions: file("${prefix}.insertions.csv", optional: true),
        tsv: file("${prefix}.tsv", optional: true),
        json: file("${prefix}.json", optional: true),
        json_auspice: file("${prefix}.auspice.json", optional: true),
        ndjson: file("${prefix}.ndjson", optional: true),
        fasta_aligned: file("${prefix}.aligned.fasta", optional: true),
        fasta_translation: files("*_translation.*.fasta", optional: true),
        nwk: file("${prefix}.nwk", optional: true),
    )

    script:
    def args = nextclade_run_args ?: ''
    prefix = output_prefix ?: id
    """
    nextclade \\
        run \\
        ${args} \\
        --jobs ${task.cpus} \\
        --input-dataset ${dataset} \\
        --output-all ./ \\
        --output-basename ${prefix} \\
        ${fasta}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.csv
    touch ${prefix}.tsv
    touch ${prefix}.json
    touch ${prefix}.auspice.json
    touch ${prefix}.aligned.fasta
    touch ${prefix}.cds_translation.test.fasta
    touch ${prefix}.nwk
    """
}
