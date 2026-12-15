// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process POOLSNP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mpileup: Path,
        reference: Path,
        max_cov: String?,
        max_cov_file: Path?,
        poolsnp_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        max_cov: file("*cov-*.txt", optional: true),
        bad_sites: file("*BS.txt.gz", optional: true),
    )

    script:
    def args = poolsnp_args ?: ''
    def prefix = output_prefix ?: id
    if (!((!max_cov && max_cov_file) || (max_cov && !max_cov_file))) {
        error("Provide either max_cov or max_cov_file, not both")
    }

    """
    PoolSNP.sh \\
        mpileup=\$PWD/${mpileup} \\
        output=\$PWD/${prefix} \\
        names=${prefix} \\
        reference=\$PWD/${reference} \\
        jobs=${task.cpus} \\
        max-cov=${max_cov ? "${max_cov}" : "\$PWD/${max_cov_file}"} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    if (!((!max_cov && max_cov_file) || (max_cov && !max_cov_file))) {
        error("Provide either max_cov or max_cov_file, not both")
    }

    """
    echo "##fileformat=VCFv4.2" > ${prefix}.vcf
    echo "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" >> ${prefix}.vcf
    gzip ${prefix}.vcf
    ${max_cov ? "touch ${prefix}_cov-${max_cov}.txt" : ""}
    echo "" | gzip > ${prefix}_BS.txt.gz
    """
}
