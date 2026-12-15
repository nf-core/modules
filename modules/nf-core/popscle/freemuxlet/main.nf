// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process POPSCLE_FREEMUXLET {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        plp: Path,
        n_sample: Integer,
        popscle_freemuxlet_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        result: file('*.clust1.samples.gz'),
        vcf: file('*.clust1.vcf.gz'),
        lmix: file('*.lmix'),
        singlet_result: file('*.clust0.samples.gz', optional: true),
        singlet_vcf: file('*.clust0.vcf.gz', optional: true),
    )

    script:
    def args = popscle_freemuxlet_args ?: ''
    def prefix = output_prefix ?: id
    """
    popscle freemuxlet \\
        --plp ${plp}/${prefix} \\
        --out ${prefix} \\
        --nsample ${n_sample} \\
        ${args}
    """

    stub:
    def args = popscle_freemuxlet_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.clust1.samples.gz
    echo "" | gzip > ${prefix}.clust1.vcf.gz
    touch ${prefix}.lmix

    if [[ "${args}" == *"--aux-files"* ]]; then
        echo "" | gzip > ${prefix}.clust0.samples.gz
        echo "" | gzip > ${prefix}.clust0.vcf.gz
    fi
    """
}
