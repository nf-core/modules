// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HIFITRIMMER_PROCESSBLAST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        blast: Path,
        yaml: Path,
        hifitrimmer_processblast_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed.gz"),
        summary: file("*.summary.json"),
        hits: file("*.hits", optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    def args = hifitrimmer_processblast_args ?: ''
    """
    hifi-trimmer process-blast \\
       -t ${task.cpus} \\
       --prefix ${prefix} \\
       ${args} \\
       ${blast} \\
       ${yaml}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.bed.gz
    touch ${prefix}.summary.json
    touch ${prefix}.hits
    """
}
