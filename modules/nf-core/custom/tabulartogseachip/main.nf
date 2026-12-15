// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_TABULARTOGSEACHIP {

    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tabular: Path,
        id_column: String,
        symbol: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        chip: file("*.chip"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    function find_column_number {
        file=\$1
        column=\$2

        head -n 1 \$file | tr '\\t' '\\n' | grep -n "^\${column}\$" | awk -F':' '{print \$1}'
    }

    id_col=\$(find_column_number ${tabular} ${id_column})
    symbol_col=\$(find_column_number ${tabular} ${symbol})
    outfile=${prefix}.chip

    echo -e "Probe Set ID\\tGene Symbol\\tGene Title" > \${outfile}.tmp
    tail -n +2 ${tabular} | awk -F'\\t' -v id=\$id_col -v symbol=\$symbol_col '{print \$id"\\t"\$symbol"\\tNA"}' >> \${outfile}.tmp
    mv \${outfile}.tmp \${outfile}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.chip
    """
}
