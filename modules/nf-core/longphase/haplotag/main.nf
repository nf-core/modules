// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LONGPHASE_HAPLOTAG {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        snps: Path,
        svs: Path?,
        mods: Path?,
        fasta: Path,
        fai: Path,
        longphase_haplotag_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.{bam,cram}"),
        log: file("*.log", optional: true),
    )

    script:
    def args = longphase_haplotag_args ?: ''
    def prefix = output_prefix ?: id
    def sv_file = svs ? "--sv-file ${svs}" : ""
    def mod_file = mods ? "--mod-file ${mods}" : ""

    """
    longphase \\
        haplotag \\
        ${args} \\
        --threads ${task.cpus} \\
        -o ${prefix} \\
        --reference ${fasta} \\
        --snp-file ${snps} \\
        --bam ${bam} \\
        ${sv_file} \\
        ${mod_file}

    if [ -f "${prefix}.out" ]; then
        mv ${prefix}.out ${prefix}.log
    fi
    """

    stub:
    def args = longphase_haplotag_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains('--cram') ? "cram" : "bam"
    def log = args.contains('--log') ? "touch ${prefix}.log" : ''
    """
    touch ${prefix}.${suffix}
    ${log}
    """
}
