// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WITTYER {
    tag id
    label 'process_single'

    container "quay.io/nf-core/wittyer:0.5.2"

    input:
    record(
        id: String,
        query_vcf: Path,
        truth_vcf: Path,
        bed: Path?,
        wittyer_config: Path?,
        wittyer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.json"),
        bench_vcf: file("*.vcf.gz"),
        bench_vcf_tbi: file("*.vcf.gz.tbi"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("WITTYER module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = wittyer_args ?: ''
    def prefix = output_prefix ?: id
    // you can not define both bed and wittyer_config
    def regions = bed ? "-b ${bed}" : ""
    def config_file = wittyer_config ? "-c ${wittyer_config}" : ""
    if ("${truth_vcf}" == "${prefix}.vcf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${query_vcf}" == "${prefix}.vcf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    // dotnet /opt/Wittyer/Wittyer.dll might need to be replaced with new docker image
    """
    mkdir bench

    dotnet /opt/Wittyer/Wittyer.dll \\
        -t ${truth_vcf} \\
        -i ${query_vcf} \\
        -o bench \\
        ${regions} \\
        ${config_file} \\
        ${args}

    mv bench/Wittyer.Stats.json ${prefix}.json
    mv bench/*.vcf.gz ${prefix}.vcf.gz
    mv bench/*.vcf.gz.tbi ${prefix}.vcf.gz.tbi

    rm -rf bench

    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("WITTYER module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id
    if ("${truth_vcf}" == "${prefix}.vcf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${query_vcf}" == "${prefix}.vcf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.json
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    """
}
