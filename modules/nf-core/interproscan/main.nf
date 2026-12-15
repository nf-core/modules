// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process INTERPROSCAN {
    tag id
    // will throw NullPointer exceptions and crush with more than 1 cpu
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        interproscan_database: Path?,
        interproscan_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs interproscan_database, 'data'

    output:
    record(
        id: id,
        tsv: file('*.tsv', optional: true),
        xml: file('*.xml', optional: true),
        gff3: file('*.gff3', optional: true),
        json: file('*.json', optional: true),
    )

    script:
    def args = interproscan_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.extension == "gz"
    def fasta_name = is_compressed ? fasta.baseName : "stripped_${fasta}"
    // InterProScan rejects '*': drop the trailing stop, mask internal ones as X so coordinates still match the input.
    def uncompress_input = is_compressed
        ? "gzip -c -d ${fasta} | sed '/^>/!{s/\\*\$//; s/\\*/X/g}' > ${fasta_name}"
        : "sed '/^>/!{s/\\*\$//; s/\\*/X/g}' ${fasta} > ${fasta_name}"
    """
    ${uncompress_input}

    if [ -d 'data' ]; then
        # Find interproscan.properties to link data/ from work directory
        INTERPROSCAN_DIR="\$( dirname "\$( dirname "\$( which interproscan.sh )" )" )"
        INTERPROSCAN_PROPERTIES="\$( find "\$INTERPROSCAN_DIR/share" -name "interproscan.properties" )"
        cp "\$INTERPROSCAN_PROPERTIES" .
        sed -i \\
            -e "s|^bin\\.directory=.*|bin.directory=\$( dirname "\$INTERPROSCAN_PROPERTIES" )/bin|" \\
            -e "s|^data\\.directory=.*|data.directory=\$PWD/data|" \\
            interproscan.properties
        # must be absolute: interproscan.sh cd's into its install dir before reading it
        export INTERPROSCAN_CONF=\$PWD/interproscan.properties
    fi # else use sample DB included with conda ( testing only! )

    interproscan.sh \\
        --cpu ${task.cpus} \\
        --input ${fasta_name} \\
        ${args} \\
        --output-file-base ${prefix}
    """

    stub:
    def args = interproscan_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.{tsv,xml,json,gff3}
    """
}
