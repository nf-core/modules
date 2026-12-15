// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOCODE_RIBOCODE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        annotation: Path,
        config: Path,
        ribocode_ribocode_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        orf_txt: file("${prefix}.txt"),
        orf_txt_collapsed: file("${prefix}_collapsed.txt"),
        orf_pdf: file("*_ORFs_category.pdf", optional: true),
        psites_hd5: files("*_psites.hd5", optional: true),
    )

    script:
    def args = ribocode_ribocode_args ?: ''
    prefix = output_prefix ?: id
    """
    # Run RiboCode and capture output to check for errors
    RiboCode \\
        -a ${annotation} \\
        -c ${config} \\
        -o ${prefix} \\
        ${args} 2>&1 | tee ribocode_output.log

    # Check if RiboCode output contains error messages
    if grep -qiE "^Error|Error:" ribocode_output.log; then
        echo "ERROR: RiboCode failed. Check the output above for details." >&2
        echo "Common causes:" >&2
        echo "  - Invalid config file from metaplots (try lower cutoffs in the RIBOCODE_METAPLOTS step, e.g., '-f0_percent 0.5', though note that this lowers confidence in resulting annotation)" >&2
        echo "  - Insufficient data from Ribo-Seq alignment" >&2
        exit 1
    fi
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.txt
    touch ${prefix}_collapsed.txt
    touch ${prefix}_ORFs_category.pdf
    touch ${prefix}_psites.hd5
    """
}
