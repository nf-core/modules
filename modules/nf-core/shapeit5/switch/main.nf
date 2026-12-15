// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHAPEIT5_SWITCH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        estimate: Path,
        estimate_index: Path,
        pedigree: Path?,
        truth: Path,
        truth_index: Path?,
        freq: Path?,
        freq_index: Path?,
        region: String,
        shapeit5_switch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        errors: files("*.txt.gz"),
    )

    script:
    def args = shapeit5_switch_args ?: ''
    def prefix = output_prefix ?: id

    def freq_cmd = freq ? "--frequency ${freq}" : ""
    def pedigree_cmd = pedigree ? "--pedigree ${pedigree}" : ""

    """
    SHAPEIT5_switch \\
        ${args} \\
        --estimation ${estimate} \\
        --region ${region} \\
        --validation ${truth} \\
        ${freq_cmd} \\
        ${pedigree_cmd} \\
        --thread ${task.cpus} \\
        --output ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.block.switch.txt.gz
    echo "" | gzip > ${prefix}.calibration.switch.txt.gz
    echo "" | gzip > ${prefix}.flipsAndSwitches.txt.gz
    echo "" | gzip > ${prefix}.frequency.switch.txt.gz
    echo "" | gzip > ${prefix}.sample.switch.txt.gz
    echo "" | gzip > ${prefix}.sample.typing.txt.gz
    echo "" | gzip > ${prefix}.type.switch.txt.gz
    echo "" | gzip > ${prefix}.variant.switch.txt.gz
    echo "" | gzip > ${prefix}.variant.typing.txt.gz
    """
}
