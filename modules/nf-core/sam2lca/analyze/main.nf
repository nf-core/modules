// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAM2LCA_ANALYZE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        database: Path?,
        sam2lca_analyze_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: file("*.csv"),
        json: file("*.json"),
        bam: file("*.bam", optional: true),
    )

    script:
    def args = sam2lca_analyze_args ?: ''
    def prefix = output_prefix ?: id
    def make_db = database ? "" : "mkdir sam2lca_db"
    def database_path = database ? "${database}" : "sam2lca_db"
    """
    ${make_db}
    sam2lca \\
        -d ${database_path} \\
        analyze \\
        ${args} \\
        -o ${prefix} \\
        ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.csv
    touch ${prefix}.json
    """
}
