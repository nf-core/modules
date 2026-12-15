// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCF2MAF {

    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        fasta: Path,
        vep_cache: Path?,
        vcf2maf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        maf: file("*.maf"),
    )

    script:
    def args = vcf2maf_args ?: ''
    def prefix = output_prefix ?: id
    def vep_cache_cmd = vep_cache ? "--vep-data ${vep_cache}" : "" // If VEP is present, it will find it and add it to commands otherwise blank
    """
    if [ "${vep_cache?.name ?: ''}" ]; then
        VEP_CMD="--vep-path \$(dirname \$(type -p vep))"
    else
        VEP_CMD=""
    fi

    vcf2maf.pl \\
        ${args} \\
        \$VEP_CMD \\
        ${vep_cache_cmd} \\
        --ref-fasta ${fasta} \\
        --input-vcf ${vcf} \\
        --output-maf ${prefix}.maf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.maf
    """
}
