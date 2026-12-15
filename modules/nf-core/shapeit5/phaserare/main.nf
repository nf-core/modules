// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHAPEIT5_PHASERARE {
    tag id
    label 'process_low'

    beforeScript """
    if cat /proc/cpuinfo | grep avx2 -q
    then
        echo "Feature AVX2 present on host"
    else
        echo "Feature AVX2 not present on host"
        exit 1
    fi
    """

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        pedigree: Path?,
        scaffold: Path,
        scaffold_index: Path,
        map: Path?,
        input_region: String,
        scaffold_region: String,
        output_suffix: String?,
        shapeit5_phaserare_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        phased_variant: file("*.{vcf,bcf,vcf.gz,bcf.gz}"),
    )

    script:
    def args = shapeit5_phaserare_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = output_suffix ?: "vcf.gz"

    if ("${input}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${scaffold}" == "${prefix}.${suffix}") {
        error("Scaffold and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def map_command = map ? "--map ${map}" : ""
    def pedigree_command = pedigree ? "--pedigree ${pedigree}" : ""

    """
    SHAPEIT5_phase_rare \\
        ${args} \\
        --input ${input} \\
        --scaffold ${scaffold} \\
        ${map_command} \\
        ${pedigree_command} \\
        --input-region ${input_region} \\
        --scaffold-region ${scaffold_region} \\
        --thread ${task.cpus} \\
        --output ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = output_suffix ?: "vcf.gz"

    def create_cmd = suffix.endsWith(".gz") ? 'echo "" | gzip >' : "touch"
    """
    ${create_cmd} ${prefix}.${suffix}
    """
}
