// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AARDVARK_MERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        indexes: Set<Path>,
        fasta: Path,
        bed: Path,
        aardvark_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file('*.summary.tsv'),
        passing_vcf: file('*.passing.vcf.gz'),
        passing_vcf_index: file('*.passing.vcf.gz.tbi'),
        passing_regions: file('*.regions.bed.gz'),
        passing_regions_index: file('*.regions.bed.gz.tbi'),
        failed_regions: file('*.failed_regions.bed.gz'),
        failed_regions_index: file('*.failed_regions.bed.gz.tbi'),
        runinfo: file('*.json'),
    )

    script:
    def args = aardvark_merge_args ?: ''
    prefix = output_prefix ?: id
    def inputs = vcfs.collect { file -> "--input-vcf ${file}" }.join(' ')

    """
    aardvark merge \\
        --threads ${task.cpus} \\
        --reference ${fasta} \\
        ${inputs} \\
        --regions ${bed} \\
        --output-vcfs ${prefix} \\
        --output-debug ${prefix} \\
        --output-summary ${prefix}.summary.tsv \\
        ${args}

    for f in ${prefix}/*; do
        mv "\$f" "${prefix}.\${f##*/}"
    done

    """

    stub:
    def args = aardvark_merge_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.passing.vcf.gz
    echo "" | gzip > ${prefix}.regions.bed.gz
    echo "" | gzip > ${prefix}.failed_regions.bed.gz
    touch ${prefix}.passing.vcf.gz.tbi
    touch ${prefix}.regions.bed.gz.tbi
    touch ${prefix}.failed_regions.bed.gz.tbi
    touch ${prefix}.summary.tsv
    touch ${prefix}.cli_settings.json
    """
}
