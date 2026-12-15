// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NGSCHECKMATE_NCM {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        files: List<Path>,
        snp_bed: Path,
        fasta: Path,
        fai: Path?,
        ngscheckmate_ncm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        corr_matrix: file("*_corr_matrix.txt"),
        matched: file("*_matched.txt"),
        all: file("*_all.txt"),
        pdf: file("*.pdf", optional: true),
        vcf: files("*.vcf", optional: true),
    )

    script:
    def args = ngscheckmate_ncm_args ?: ''
    def prefix = output_prefix ?: id
    def unzip = files.any { f -> f.name.endsWith(".vcf.gz") }
    """
    if ${unzip}
    then
        for VCFGZ in *.vcf.gz; do
            gunzip -cdf \$VCFGZ > \$( basename \$VCFGZ .gz );
        done
    fi

    NCM_REF="./"${fasta} ncm.py -d . -bed ${snp_bed} -O . -N ${prefix} ${args}

    if ${unzip}
    then
        rm -f *.vcf  # clean up decompressed vcfs
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_output_corr_matrix.txt
    touch ${prefix}_matched.txt
    touch ${prefix}_all.txt
    touch ${prefix}.pdf
    """
}
