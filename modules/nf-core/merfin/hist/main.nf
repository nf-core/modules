// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MERFIN_HIST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta_assembly: Path,
        meryl_db_reads: Path,
        lookup_table: Path?,
        seqmers: Path?,
        peak: String,
        merfin_hist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hist: file("*.hist"),
        log_stderr: file("*.hist.stderr.log"),
    )

    script:
    def args = merfin_hist_args ?: ''
    def prefix = output_prefix ?: id
    def optional_lookup_table = lookup_table ? "-prob ${lookup_table}" : ""
    def optional_seqmers = seqmers ? "-seqmers ${seqmers}" : ""
    def mem_adjust = "${task.memory}".replaceAll(' ', '') // Memory parameter - essential to avoid crash
    """
    merfin -hist \\
        -threads ${task.cpus} \\
        -memory ${mem_adjust} \\
        ${args} \\
        -sequence ${fasta_assembly} \\
        -readmers ${meryl_db_reads} \\
        -peak ${peak} \\
        ${optional_lookup_table} \\
        ${optional_seqmers} \\
        -output ${prefix}.hist \\
        2>| >( tee ${prefix}.hist.stderr.log )
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.hist
    touch ${prefix}.hist.stderr.log
    """
}
