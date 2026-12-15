// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_TABULARTOGSEAGCT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tabular: Path,
        custom_tabulartogseagct_args: Map<String, String>?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gct: file("*.gct"),
    )

    script:
    def args = custom_tabulartogseagct_args ?: [:]
    def prefix = output_prefix ?: id
    def separator = args.separator ? "${args.separator}" : (tabular.name.endsWith(".csv") ? ',' : '\t')
    separator = separator == '\t' ? '\\t' : separator

    """
    n_columns=\$(head -n 1 ${tabular} | tr "${separator}" "\\n" | wc -l)
    n_lines=\$(wc -l < ${tabular})
    gct_file=${prefix}.gct

    echo -e "#1.2\$(printf '\\t%.0s' {1..\$n_columns})\\n\$((n_lines-1))\\t\$((n_columns-1))\$(printf '\\t%.0s' {1..\$((n_columns-1))})" > \$gct_file
    echo -e "NAME\\tDESCRIPTION\\t\$(head -n 1 ${tabular} | cut -f1 -d\$'${separator}' --complement | awk -F'${separator}' 'BEGIN { OFS = "\\t"}; {\$1=\$1}1' )" >> \$gct_file
    cat ${tabular} | tail -n +2 | awk -F'${separator}' 'BEGIN { OFS = "\\t"} {\$1=\$1"\\tNA"}1' >> \$gct_file
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gct
    """
}
