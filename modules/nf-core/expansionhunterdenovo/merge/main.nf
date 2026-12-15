// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EXPANSIONHUNTERDENOVO_MERGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        manifest: Path,
        fasta: Path,
        fasta_fai: Path,
        expansionhunterdenovo_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged_profiles: file("*.multisample_profile.json"),
    )

    script:
    def args = expansionhunterdenovo_merge_args ?: ''
    def prefix = output_prefix ?: id

    """
    ExpansionHunterDenovo merge \\
        --manifest ${manifest} \\
        --reference ${fasta} \\
        --output-prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.multisample_profile.json
    """
}
