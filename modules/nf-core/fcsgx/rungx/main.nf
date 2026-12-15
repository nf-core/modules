// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FCSGX_RUNGX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        taxid: String,
        fasta: Path,
        gxdb: Path,
        ramdisk_path: String?,
        fcsgx_rungx_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fcsgx_report: file("*.fcs_gx_report.txt"),
        taxonomy_report: file("*.taxonomy.rpt"),
        log: file("*.summary.txt"),
        hits: file("*.hits.tsv.gz", optional: true),
    )

    script:
    def args = fcsgx_rungx_args ?: ''
    def prefix = output_prefix ?: id
    def database = ramdisk_path ?: "${gxdb}"
    def copy_db = ramdisk_path
        ? """
    if [ -d "${database}" ]; then
        echo "ERROR: Database exists in memory, and may be in use by another process" >&2
        ls -l ${database}
        exit 1
    fi
    # Clean up shared memory on exit
    trap "rm -rf ${database}" EXIT
    # Copy DB to RAM-disk when supplied. Otherwise, rungx is very slow.
    rclone copy ${gxdb} ${database}

    """
        : ""
    copy_db + """
    export GX_NUM_CORES=${task.cpus}
    run_gx.py \\
        --fasta ${fasta} \\
        --gx-db ${database} \\
        --tax-id ${taxid} \\
        --generate-logfile true \\
        --out-basename ${prefix} \\
        --out-dir . \\
        ${args}
    """

    stub:
    // def args = task.ext.args ?: ''
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fcs_gx_report.txt
    touch ${prefix}.taxonomy.rpt
    touch ${prefix}.summary.txt
    echo "" | gzip > ${prefix}.hits.tsv.gz
    """
}
