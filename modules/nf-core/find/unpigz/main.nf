// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FIND_UNPIGZ {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        files_in: Set<Path>,
        find_unpigz_args: String?
    )

    stage:
    stageAs files_in, 'gzipped/*'

    output:
    record(
        id: id,
        file_out: files("ungzipped/*"),
    )

    script:
    def args = find_unpigz_args ?: ""

    if (files_in.any { file -> !file.name.endsWith('.gz') }) {
        error("All files provided to this module must be gzipped (and have the .gz extension).")
    }

    """
    mkdir -p ungzipped
    while IFS= read -r -d \$'\\0' file; do
        unpigz \\
            ${args} \\
            -cd \\
            --processes ${task.cpus} \\
            \$file \\
            > ungzipped/\$( basename \$file .gz )
    done < <( find gzipped/ -name '*.gz' -print0 )
    """

    stub:
    """
    mkdir -p ungzipped
    touch ungzipped/test_file.txt
    """
}
