// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARNET_PREDICT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    // tumor-only panel of normals: varnet-predict finds it by this name in --resource_dir
    record(
        id: String,
        input_tumor: Path,
        index_tumor: Path,
        input_normal: Path?,
        index_normal: Path?,
        candidates: Path,
        fasta: Path,
        fai: Path,
        pon: Path?,
        varnet_predict_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs candidates, 'candidates'
    stageAs pon, 'varnet_resources/1000g_pon.hg38.vcf.gz'

    output:
    record(
        id: id,
        vcf: file("${prefix}/${prefix}.vcf.gz"),
        predictions: file("${prefix}/predictions", type: 'dir'),
    )

    script:
    def args = varnet_predict_args ?: ''
    prefix = output_prefix ?: id
    def normal = input_normal ? "--normal_bam ${input_normal}" : ""
    def resources = pon ? "--resource_dir varnet_resources" : ""
    if (!input_normal && !resources) {
        error("VARNET_PREDICT tumor-only mode needs the panel of normals from https://doi.org/10.6084/m9.figshare.34420128 (or varnet-download-resources).")
    }
    """
    export TF_CPP_MIN_LOG_LEVEL=3

    # varnet-predict expects the candidates from varnet-filter at <output_dir>/<sample_name>/candidates
    mkdir -p ${prefix}
    cp -RL ${candidates} ${prefix}/candidates

    varnet-predict \\
        --sample_name ${prefix} \\
        ${normal} \\
        --tumor_bam ${input_tumor} \\
        --reference ${fasta} \\
        --output_dir . \\
        --processes ${task.cpus} \\
        ${resources} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/predictions/snvs ${prefix}/predictions/indels
    touch ${prefix}/predictions/snvs/Predictions.csv
    touch ${prefix}/predictions/indels/Predictions.csv
    echo "" | gzip > ${prefix}/${prefix}.vcf.gz
    """
}
