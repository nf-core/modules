// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPVARIANT_VCFSTATSREPORT {
    tag id
    label 'process_single'

    // FIXME Conda is not supported at the moment
    // BUG https://github.com/nf-core/modules/issues/1754
    // BUG https://github.com/bioconda/bioconda-recipes/issues/30310
    container "docker.io/google/deepvariant:1.10.0"

    input:
    record(
        id: String,
        vcf: Path,
        deepvariant_vcfstatsreport_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("${prefix}.visual_report.html"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPVARIANT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = deepvariant_vcfstatsreport_args ?: ''
    prefix = output_prefix ?: id
    """
    /opt/deepvariant/bin/vcf_stats_report \\
        --input_vcf=${vcf} \\
        --outfile_base ${prefix} \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPVARIANT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: id
    """
    touch ${prefix}.visual_report.html

    """
}
