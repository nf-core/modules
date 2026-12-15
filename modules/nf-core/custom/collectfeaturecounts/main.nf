// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_COLLECTFEATURECOUNTS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        inputfiles: Set<Path>,
        output_prefix: String?
    )

    stage:
    stageAs inputfiles, "input/*"
    stageAs file("${moduleDir}/scripts/collectfeaturecounts.R", checkIfExists: true), 'collectfeaturecounts.R'

    output:
    record(
        id: id,
        counts: file("${prefix}.counts.tsv.gz"),
    )

    script:
    prefix = output_prefix ?: id
    """
    ./collectfeaturecounts.R '${task.cpus}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.counts.tsv
    gzip ${prefix}.counts.tsv
    """
}
