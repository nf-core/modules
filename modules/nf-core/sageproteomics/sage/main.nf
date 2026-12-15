// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAGEPROTEOMICS_SAGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mzml: List<Path>,
        fasta_proteome: Path,
        base_config: Path
    )

    stage:
    stageAs mzml, '*.mzML'

    output:
    record(
        id: id,
        results_tsv: file("results.sage.tsv"),
        results_json: file("results.json"),
        results_pin: file("results.sage.pin"),
        tmt_tsv: file("tmt.tsv", optional: true),
        lfq_tsv: file("lfq.tsv", optional: true),
    )

    script:
    """
    export RAYON_NUM_THREADS=${task.cpus}

    sage ${base_config} \\
        --disable-telemetry-i-dont-want-to-improve-sage \\
        --fasta ${fasta_proteome} \\
        --write-pin \\
        *.mzML
    """

    stub:
    """
    touch results.json
    touch results.sage.tsv
    touch results.sage.pin
    """
}
