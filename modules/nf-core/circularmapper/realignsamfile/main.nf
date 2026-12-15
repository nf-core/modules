// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CIRCULARMAPPER_REALIGNSAMFILE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        elongated_chr_list: Path?,
        elongation_factor: String,
        circularmapper_realignsamfile_args: String?,
        output_prefix: String?
    )

    output:
    // NOTE: The elongated_chr_list is not used in the script, but is an implicit input that realignsamfile requires when using the `-f true` option.
    //          In its absence, when `-f true` is set, realignsamfile will remove all @SQ tags from the BAM header, breaking the bamfile.
    record(
        id: id,
        bam: file("*_realigned.bam"),
    )

    script:
    def args = circularmapper_realignsamfile_args ?: ''
    def prefix = output_prefix ?: id
    """
    realignsamfile \\
        -Xmx${task.memory.toGiga()}g \\
        ${args} \\
        -e ${elongation_factor} \\
        -i ${bam} \\
        -r ${fasta}

    ## realignsamfile has a hardcoded output name. Rename if necessary to use prefix.
    if [[ "${bam.baseName}_realigned.bam" != "${prefix}_realigned.bam" ]]; then
        mv ${bam.baseName}_realigned.bam ${prefix}_realigned.bam
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_realigned.bam
    """
}
