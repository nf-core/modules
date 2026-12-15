// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIDAS_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: Path,
        mode: String,
        midas_run_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs db, 'db/*'

    output:
    record(
        id: id,
        results: file("${prefix}/*"),
    )

    script:
    def args = midas_run_args ?: ''
    prefix = output_prefix ?: id

    if (single_end) {
        """
        run_midas.py \\
            ${mode} \\
            ${prefix} \\
            -d ${db} \\
            ${args} \\
            -1 ${reads[0]} \\
            -t ${task.cpus}
        """
    }
    else {
        """
        run_midas.py \\
            ${mode} \\
            ${prefix} \\
            -d ${db} \\
            ${args} \\
            -1 ${reads[0]} \\
            -2 ${reads[1]} \\
            -t ${task.cpus}
        """
    }

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}/species
    touch "${prefix}/species/species_profile.tsv"
    touch "${prefix}/species/log.txt"
    """
}
