// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMSTATS_GENERALSTATS {
    tag id
    label 'process_single'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bamstats_generalstats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
    )

    script:
    def args = bamstats_generalstats_args ?: ''
    def prefix = output_prefix ?: id
    // Several ARGS are available.
    //  -a is a helpfu; one where you can add a BED file
    //  -u, --uniq outputs genomic coverage statistics for uniqely mapped reads
    """
    bamstats \\
        -i ${bam} \\
        ${args} \\
        -c ${task.cpus} \\
        -o ${prefix}.json
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.json
    """
}
