// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METABAT2_METABAT2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        depth: Path?,
        metabat2_metabat2_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, 'input_bins/'

    output:
    record(
        id: id,
        tooshort: file("*.tooShort.fa.gz", optional: true),
        lowdepth: file("*.lowDepth.fa.gz", optional: true),
        unbinned: file("*.unbinned.fa.gz", optional: true),
        membership: file("*.tsv.gz", optional: true),
        fasta: files("*[!lowDepth|tooShort|unbinned].fa.gz", optional: true),
    )

    script:
    def args = metabat2_metabat2_args ?: ''
    def prefix = output_prefix ?: id
    def clean_depth = "${depth}".replaceFirst(/\.gz$/, '')
    def decompress_depth = depth && "${depth}" != clean_depth ? "gzip -d -f ${depth}" : ""
    def depth_input = depth ? "-a ${clean_depth}" : ""
    """
    ${decompress_depth}

    metabat2 \\
        ${args} \\
        -i ${fasta} \\
        ${depth_input} \\
        -t ${task.cpus} \\
        --saveCls \\
        -o ${prefix}

    gzip -cn ${prefix} > ${prefix}.tsv.gz
    find . -maxdepth 1 -name "*.fa" -type f | xargs -t -n 1 bgzip -@ ${task.cpus}
    """

    stub:
    def args = metabat2_metabat2_args ?: ''
    def prefix = output_prefix ?: id
    def decompress_depth = depth ? "gzip -d -f ${depth}" : ""
    def depth_file = depth ? "-a ${depth.baseName}" : ""
    """
    echo "" | gzip > ${prefix}.1.fa.gz
    echo "" | gzip > ${prefix}.1.tooShort.fa.gz
    echo "" | gzip > ${prefix}.1.lowDepth.fa.gz
    echo "" | gzip > ${prefix}.1.unbinned.fa.gz
    echo "" | gzip > ${prefix}.tsv.gz
    echo "${args}"
    echo "${decompress_depth}"
    echo "${depth_file}"
    """
}
