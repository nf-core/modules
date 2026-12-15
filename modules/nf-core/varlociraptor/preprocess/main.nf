// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARLOCIRAPTOR_PREPROCESS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        candidates: Path,
        alignment_json: Path?,
        fasta: Path,
        fai: Path,
        varlociraptor_preprocess_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bcf: file("*.bcf"),
    )

    script:
    def args = varlociraptor_preprocess_args ?: ''
    def prefix = output_prefix ?: id
    def alignment_properties_json = alignment_json ? "--alignment-properties ${alignment_json}" : ""
    """
    varlociraptor preprocess variants \\
        ${fasta} \\
        ${alignment_properties_json} \\
        --bam ${bam} \\
        --candidates ${candidates} \\
        ${args} \\
        --output ${prefix}.bcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bcf
    """
}
