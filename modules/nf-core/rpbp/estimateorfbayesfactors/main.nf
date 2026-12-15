// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RPBP_ESTIMATEORFBAYESFACTORS {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        profiles: Path,
        orfs_genomic_bed: Path,
        rpbp_estimateorfbayesfactors_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bayes_factors: file("${prefix}.bed.gz"),
    )

    script:
    def args = rpbp_estimateorfbayesfactors_args ?: ''
    prefix = output_prefix ?: "${id}.bayes-factors"
    """
    RPBP_MODELS_BASE=\$(python3 -c "import os, inspect, rpbp; print(os.path.join(os.path.dirname(inspect.getfile(rpbp)), 'models'))")
    TRANSLATED=\$(ls "\$RPBP_MODELS_BASE"/translated/*.stan)
    UNTRANSLATED=\$(ls "\$RPBP_MODELS_BASE"/untranslated/*.stan)

    estimate-orf-bayes-factors \\
        ${profiles} \\
        ${orfs_genomic_bed} \\
        ${prefix}.bed.gz \\
        --translated-models \$TRANSLATED \\
        --untranslated-models \$UNTRANSLATED \\
        --num-cpus ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.bayes-factors"
    """
    echo "" | gzip > ${prefix}.bed.gz
    """
}
