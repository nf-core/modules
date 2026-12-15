// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METABAT2_JGISUMMARIZEBAMCONTIGDEPTHS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        metabat2_jgisummarizebamcontigdepths_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        depth: file("*.txt.gz"),
    )

    script:
    def args = metabat2_jgisummarizebamcontigdepths_args ?: ''
    def prefix = output_prefix ?: id
    """
    export OMP_NUM_THREADS=${task.cpus}

    jgi_summarize_bam_contig_depths \\
        --outputDepth ${prefix}.txt \\
        ${args} \\
        ${bam}

    bgzip --threads ${task.cpus} ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.txt.gz
    """
}
