// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARNET_GETREF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dbsnp: file("${prefix}/GrCh38-dbSNP-build-156-common-variants-0-indexed-CHROMPOS.npz"),
        gnomad: file("${prefix}/combined_gnomAD_v4.1_genomes_exomes_dict.hg38.chunks.npz"),
        pon: file("${prefix}/1000g_pon.hg38.vcf.gz"),
    )

    script:
    prefix = output_prefix ?: id
    """
    # bioconda wrapper for download_resources.sh (VarNet README, tumor-only mode):
    # downloads the GRCh38 tumor-only resources (3.9 GB) from figshare and checks their md5 sums
    varnet-download-resources ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/GrCh38-dbSNP-build-156-common-variants-0-indexed-CHROMPOS.npz
    touch ${prefix}/combined_gnomAD_v4.1_genomes_exomes_dict.hg38.chunks.npz
    echo "" | gzip > ${prefix}/1000g_pon.hg38.vcf.gz
    """
}
