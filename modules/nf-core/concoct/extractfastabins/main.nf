// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONCOCT_EXTRACTFASTABINS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        original_fasta: Path,
        csv: Path,
        concoct_extractfastabins_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}/*.fa.gz"),
    )

    script:
    def args = concoct_extractfastabins_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}

    extract_fasta_bins.py \\
        ${args} \\
        ${original_fasta} \\
        ${csv} \\
        --output_path ${prefix}

    ## Add prefix to each file to disambiguate one sample's 1.fa, 2.fa from sample2
    for i in ${prefix}/*.fa; do
        mv \${i} \${i/\\///${prefix}_}
        gzip \${i/\\///${prefix}_}
    done
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    echo "" | gzip > ${prefix}/${prefix}.fa.gz
    """
}
