// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

/*
 * Perform spectrum identification using Comet.
 */
process COMET {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mzml: Path,
        fasta: Path,
        comet_params: Path,
        comet_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        params: file("${prefix}*.comet.params"),
        sqt: file("${prefix}*.sqt", optional: true),
        txt: file("${prefix}*.txt", optional: true),
        pepxml: file("${prefix}*.pep.xml", optional: true),
        mzid: file("${prefix}*.mzid", optional: true),
        pin: file("${prefix}*.pin", optional: true)
    )

    script:
    def args = comet_args ?: ''
    prefix = output_prefix ?: id

    """
    PARAMS_FILE="${prefix}.comet.params"

    if [ "${comet_params}" != "\${PARAMS_FILE}" ]; then
        # the param file has a different name than the required -> copy it to the required name
        cp ${comet_params} \${PARAMS_FILE}
    fi

    # adjust runtime parameters
    sed -i 's;database_name =.*;database_name = ${fasta};' \${PARAMS_FILE}
    sed -i "s;^num_threads.*;num_threads = ${task.cpus};" \${PARAMS_FILE}

    # run comet
    comet \\
        ${args} \\
        -P\${PARAMS_FILE} \\
        -N${prefix} \\
        ${mzml}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.comet.params
    touch ${prefix}.sqt
    touch ${prefix}.txt
    touch ${prefix}.pep.xml
    touch ${prefix}.mzid
    touch ${prefix}.pin
    """
}
