// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARLOCIRAPTOR_CALLVARIANTS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        scenario: Path,
        scenario_aliases: List<String>,
        varlociraptor_callvariants_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bcf: file("*.bcf"),
    )

    script:
    def args = varlociraptor_callvariants_args ?: ''
    def prefix = output_prefix ?: "${id}_called"

    //If we use a scenario file and if there is more than 1 vcf, then collect scenario_aliaes and vcfs to scenario_alias_0=vcf_0 scenario_alias_1=vcf_1, etc
    //If we use a scenario file and if there is exactly 1 vcf, then scenario_alias=vcf
    def scenario_samples = vcfs.size() > 1 ? (0..<Math.min(scenario_aliases.size(), vcfs.size())).collect { i -> "${scenario_aliases[i]}=${vcfs[i]}" }.join(' ') : "${scenario_aliases.join(' ')}=${vcfs.join(' ')}"
    """
    varlociraptor call variants \\
        --output ${prefix}.bcf \\
        generic --scenario ${scenario} --obs ${scenario_samples} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: "${id}_called"
    """
    touch ${prefix}.bcf
    """
}
