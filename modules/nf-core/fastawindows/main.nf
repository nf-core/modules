// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTAWINDOWS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fastawindows_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        freq: file("fw_out/*_freq_windows.tsv"),
        mononuc: file("fw_out/*_mononuc_windows.tsv"),
        dinuc: file("fw_out/*_dinuc_windows.tsv"),
        trinuc: file("fw_out/*_trinuc_windows.tsv"),
        tetranuc: file("fw_out/*_tetranuc_windows.tsv"),
    )

    script:
    def args = fastawindows_args ?: ''
    def prefix = output_prefix ?: id
    """
    rm -rf fw_out
    env RAYON_NUM_THREADS=${task.cpus} \\
    fasta_windows \\
        ${args} \\
        --fasta ${fasta} \\
        --output ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p fw_out

    touch fw_out/${prefix}_freq_windows.tsv
    touch fw_out/${prefix}_mononuc_windows.tsv
    touch fw_out/${prefix}_dinuc_windows.tsv
    touch fw_out/${prefix}_trinuc_windows.tsv
    touch fw_out/${prefix}_tetranuc_windows.tsv
    """
}
