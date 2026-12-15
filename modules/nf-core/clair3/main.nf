// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLAIR3 {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path?,
        user_model: Path?,
        reference: Path,
        index: Path,
        packaged_model: String?,
        platform: String,
        clair3_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}merge_output.vcf.gz"),
        tbi: file("${prefix}merge_output.vcf.gz.tbi"),
        phased_vcf: file("${prefix}phased_merge_output.vcf.gz", optional: true),
        phased_tbi: file("${prefix}phased_merge_output.vcf.gz.tbi", optional: true),
        gvcf: file("${prefix}merge_output.gvcf.gz", optional: true),
        gtbi: file("${prefix}merge_output.gvcf.gz.tbi", optional: true),
    )

    script:
    if (packaged_model && user_model) {
        error("Two models specified ${user_model} and ${packaged_model}, specify one of them.")
    }
    // bioconda clair3 bundles its models next to run_clair3.sh, wherever the environment is installed
    def model = user_model ? "${user_model}" : "\$(dirname \$(command -v run_clair3.sh))/models/${packaged_model}"
    def args = clair3_args ?: ''
    def bed_arg = bed ? "--bed_fn=\${PWD}/${bed}" : ''
    prefix = output_prefix ?: id
    """
    run_clair3.sh \\
        --bam_fn=\${PWD}/${bam} \\
        --ref_fn=\${PWD}/${reference} \\
        --threads=${task.cpus} \\
        --output=. \\
        --platform=${platform} \\
        --model_path=${model} \\
        ${bed_arg} \\
        ${args}

    # Rename to add prefix
    for file in merge_output.vcf.gz \
            merge_output.vcf.gz.tbi \
            phased_merge_output.vcf.gz \
            phased_merge_output.vcf.gz.tbi \
            merge_output.gvcf.gz \
            merge_output.gvcf.gz.tbi; do
    if [ -e "\$file" ]; then
        mv "\$file" "${prefix}\$file"
    fi
    done
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}phased_merge_output.vcf.gz
    touch ${prefix}phased_merge_output.vcf.gz.tbi
    echo "" | gzip > ${prefix}merge_output.vcf.gz
    touch ${prefix}merge_output.vcf.gz.tbi
    echo "" | gzip > ${prefix}merge_output.gvcf.gz
    touch ${prefix}merge_output.gvcf.gz.tbi
    """
}
