// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EXPANSIONHUNTERDENOVO_PROFILE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment_file: Path,
        alignment_index: Path,
        fasta: Path,
        fasta_fai: Path,
        expansionhunterdenovo_profile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        locus_tsv: file("*.locus.tsv"),
        motif_tsv: file("*.motif.tsv"),
        str_profile: file("*.str_profile.json"),
    )

    script:
    def args = expansionhunterdenovo_profile_args ?: ''
    def prefix = output_prefix ?: id

    """
    ExpansionHunterDenovo profile \\
        --reads ${alignment_file} \\
        --reference ${fasta} \\
        --output-prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.locus.tsv
    touch ${prefix}.motif.tsv
    touch ${prefix}.str_profile.json
    """
}
