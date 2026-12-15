// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPVARIANT_RUNDEEPVARIANT {
    tag id
    label 'process_high'

    // FIXME Conda is not supported at the moment
    // https://github.com/bioconda/bioconda-recipes/pull/45214#issuecomment-1890937836
    // BUG https://github.com/nf-core/modules/issues/1754
    // BUG https://github.com/bioconda/bioconda-recipes/issues/30310
    container "docker.io/google/deepvariant:1.10.0"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        gzi: Path?,
        par_bed: Path?,
        deepvariant_rundeepvariant_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        vcf_index: file("${prefix}.vcf.gz.{tbi,csi}"),
        gvcf: file("${prefix}.g.vcf.gz"),
        gvcf_index: file("${prefix}.g.vcf.gz.{tbi,csi}"),
        report: file("${prefix}.visual_report.html", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPVARIANT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = deepvariant_rundeepvariant_args ?: ''
    prefix = output_prefix ?: id
    def regions = intervals ? "--regions=${intervals}" : ""
    def par_regions = par_bed ? "--par_regions_bed=${par_bed}" : ""

    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    mkdir -p \$MPLCONFIGDIR

    /opt/deepvariant/bin/run_deepvariant \\
        --ref=${fasta} \\
        --reads=${input} \\
        --output_vcf=${prefix}.vcf.gz \\
        --output_gvcf=${prefix}.g.vcf.gz \\
        ${args} \\
        ${regions} \\
        ${par_regions} \\
        --intermediate_results_dir=tmp \\
        --num_shards=${task.cpus}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPVARIANT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: id
    """
    echo "stub" | gzip > ${prefix}.vcf.gz
    echo "stub" | gzip > ${prefix}.vcf.gz.tbi
    echo "stub" | gzip > ${prefix}.g.vcf.gz
    echo "stub" | gzip > ${prefix}.g.vcf.gz.tbi
    """
}
