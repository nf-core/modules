// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PURECLIP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ipbam: Path,
        controlbam: Path,
        ipbai: Path,
        controlbai: Path,
        genome_fasta: Path,
        input_control: Boolean,
        pureclip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        crosslinks: file("${prefix}_pureclip_crosslinks.bed"),
        peaks: file("${prefix}_pureclip_peaks.bed"),
    )

    script:
    def args = pureclip_args ?: ''
    prefix = output_prefix ?: id

    if (input_control) {
        control_bam = "-ibam ${controlbam}"
        control_bai = "-ibai ${controlbai}"
    }
    else {
        control_bam = ""
        control_bai = ""
    }

    """
    pureclip \
        -i ${ipbam} \
        -bai ${ipbai} \
        -g ${genome_fasta} \
        -nt ${task.cpus} \
        -o ${prefix}_pureclip_crosslinks.bed \
        -or ${prefix}_pureclip_peaks.bed \
        ${control_bam} \
        ${control_bai} \
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_pureclip_crosslinks.bed
    touch ${prefix}_pureclip_peaks.bed
    """
}
