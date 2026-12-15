// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOCODE_METAPLOTS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        annotation: Path,
        ribocode_metaplots_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        config: file("*config.txt"),
        pdf: file("*.pdf"),
    )

    script:
    def args = ribocode_metaplots_args ?: ''
    def prefix = output_prefix ?: id
    """
    metaplots \\
        -a ${annotation} \\
        -r ${bam} \\
        -o ${prefix} \\
        ${args}

    # Check config file has a sample config line (non-empty, doesn't start with #)
    if ! grep -qE '^[^#[:space:]]' ${prefix}_pre_config.txt; then
        echo "ERROR: metaplots created config file with no data (only header)." >&2
        echo "This usually indicates insufficient periodic signal in Ribo-Seq data." >&2
        echo "Consider lowering the cutoff via ext.args (e.g., '-f0_percent 0.5')." >&2
        exit 1
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_config.txt
    touch ${prefix}_report.pdf
    """
}
