// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNPSITES {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        snpsites_args: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fas"),
        constant_sites: file("*.sites.txt"),
        constant_sites_string: env('CONSTANT_SITES'),
    )

    script:
    def args = snpsites_args ?: ''
    """
    snp-sites \\
        ${alignment} \\
        ${args} \\
        > filtered_alignment.fas

    echo \$(snp-sites -C ${alignment}) > constant.sites.txt

    export CONSTANT_SITES=\$(cat constant.sites.txt)
    """

    stub:
    """
    touch filtered_alignment.fas
    touch constant.sites.txt
    export CONSTANT_SITES=\$(cat constant.sites.txt)
    """
}
