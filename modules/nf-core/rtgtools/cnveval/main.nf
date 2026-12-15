// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RTGTOOLS_CNVEVAL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query_vcf: Path,
        query_vcf_tbi: Path,
        truth_vcf: Path,
        truth_vcf_tbi: Path,
        evaluation_regions_bed: Path,
        rtgtools_cnveval_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        baseline_bed: file("*.baseline.bed.gz"),
        calls_bed: file("*.calls.bed.gz"),
        weighted_roc: file("*.weighted_roc.tsv.gz"),
        summary: file("*.summary.txt"),
    )

    script:
    def args = rtgtools_cnveval_args ?: ""
    def prefix = output_prefix ?: id
    def avail_mem = task.memory ? "${task.memory.toGiga()}G" : ""

    """
    rtg RTG_MEM=${avail_mem} cnveval \\
        ${args} \\
        --baseline=${truth_vcf} \\
        --calls=${query_vcf} \\
        --evaluation-regions=${evaluation_regions_bed} \\
        --output=${prefix} \\
        --threads=${task.cpus}

    mv ${prefix}/done ${prefix}/progress . 2>/dev/null || true
    for f in ${prefix}/*; do
        mv "\$f" "${prefix}.\${f##*/}"
    done
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo | gzip > ${prefix}.baseline.bed.gz
    echo | gzip > ${prefix}.calls.bed.gz
    echo | gzip > ${prefix}.weighted_roc.tsv.gz
    touch ${prefix}.summary.txt
    """
}
