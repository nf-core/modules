// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARLOCIRAPTOR_ESTIMATEALIGNMENTPROPERTIES {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        varlociraptor_estimatealignmentproperties_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment_properties_json: file("*.alignment-properties.json"),
    )

    script:
    def args = varlociraptor_estimatealignmentproperties_args ?: ''
    def prefix = output_prefix ?: id
    """
    varlociraptor estimate alignment-properties \\
        ${fasta} \\
        --bams ${bam} \\
        ${args} \\
        > ${prefix}.alignment-properties.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.alignment-properties.json
    """
}
