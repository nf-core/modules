// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FIND_CONCATENATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        files_in: List<Path>,
        find_concatenate_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs files_in, 'to_concatenate/*'

    output:
    record(
        id: id,
        file_out: file(prefix),
    )

    script:
    def args = find_concatenate_args ?: ""

    // | input     | output     | command1 | command2 |
    // |-----------|------------|----------|----------|
    // | gzipped   | gzipped    | cat      |          |
    // | ungzipped | ungzipped  | cat      |          |
    // | gzipped   | ungzipped  | pigz     |          |
    // | ungzipped | gzipped    | cat      | pigz     |

    // Use input file ending as default
    // get file extensions, if extension is .gz then get the second to last extension as well
    def file_extensions = files_in
        .collect { in_file ->
            in_file.name.endsWith('.gz')
                ? in_file.name.replaceFirst(/^.*?((\.[^.]*)?\.gz)$/, '$1')
                : in_file.name.replaceFirst(/^.*?(\.[^.]*)?$/, '$1')
        }
        .toList()

    // Use input file ending as default for output file
    prefix = output_prefix ?: "${id}${file_extensions[0]}"

    if (files_in.any { f -> f.name.endsWith('.gz') } && !files_in.every { f -> f.name.endsWith('.gz') }) {
        error("All files provided to this module must either be gzipped (and have the .gz extension) or unzipped (and not have the .gz extension). A mix of both is not allowed.")
    }

    def in_zip = files_in[0].name.endsWith('.gz')
    def out_zip = output_prefix ? output_prefix.endsWith('.gz') : file_extensions[0].endsWith('.gz')

    def out_fname = in_zip && out_zip ? prefix : prefix.endsWith('.gz') ? prefix.replace('.gz', '') : prefix

    def cmd1 = in_zip && !out_zip ? "pigz -cd -p ${task.cpus}" : "cat"
    def cmd2 = !in_zip && out_zip ? "pigz -p ${task.cpus} ${args} ${out_fname}" : ""

    """
    while IFS= read -r -d \$'\\0' file; do
            ${cmd1} \$file \\
                >> ${out_fname}
        done < <( find to_concatenate/ -mindepth 1 -print0 | sort -z )

    ${cmd2}
    """

    stub:
    prefix = output_prefix ?: id

    if (files_in.any { f -> f.name.endsWith('.gz') } && !files_in.every { f -> f.name.endsWith('.gz') }) {
        error("All files provided to this module must either be gzipped (and have the .gz extension) or unzipped (and not have the .gz extension). A mix of both is not allowed.")
    }

    """
    touch ${prefix}
    """
}
