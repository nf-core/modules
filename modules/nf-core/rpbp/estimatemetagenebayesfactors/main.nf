// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RPBP_ESTIMATEMETAGENEBAYESFACTORS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        profile_csv: Path,
        rpbp_estimatemetagenebayesfactors_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bayes_factors: file("${prefix}.csv.gz"),
    )

    script:
    def args = rpbp_estimatemetagenebayesfactors_args ?: ''
    prefix = output_prefix ?: "${id}.metagene-bayes"
    """
    RPBP_MODELS_BASE=\$(python3 -c "import os, inspect, rpbp; print(os.path.join(os.path.dirname(inspect.getfile(rpbp)), 'models'))")
    PERIODIC=\$(ls "\$RPBP_MODELS_BASE"/periodic/*.stan)
    NONPERIODIC=\$(ls "\$RPBP_MODELS_BASE"/nonperiodic/*.stan)

    estimate-metagene-profile-bayes-factors \\
        ${profile_csv} \\
        ${prefix}.csv.gz \\
        --periodic-models \$PERIODIC \\
        --nonperiodic-models \$NONPERIODIC \\
        --num-cpus ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.metagene-bayes"
    """
    echo "" | gzip > ${prefix}.csv.gz
    """
}
