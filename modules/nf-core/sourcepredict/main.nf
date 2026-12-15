// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOURCEPREDICT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        kraken_parse: Path,
        sources: Path,
        labels: Path,
        taxa_sqlite: Path,
        taxa_sqlite_traverse_pkl: Path,
        sourcepredict_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs taxa_sqlite, '.etetoolkit/*'
    stageAs taxa_sqlite_traverse_pkl, '.etetoolkit/*'

    output:
    record(
        id: id,
        report: file("*.sourcepredict.csv"),
    )

    script:
    def args = sourcepredict_args ?: ''
    def prefix = output_prefix ?: id
    """
    export NUMBA_CACHE_DIR='./tmp'
    export HOME='./'

    sourcepredict \\
        -s ${sources} \\
        -l ${labels} \\
        ${args} \\
        -t ${task.cpus} \\
        -o ${prefix}.sourcepredict.csv \\
        ${kraken_parse}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.sourcepredict.csv
    """
}
