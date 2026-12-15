// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_JACKHMMER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        seqdb: Path,
        write_align: Boolean,
        write_target: Boolean,
        write_domain: Boolean,
        hmmer_jackhmmer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file('*.txt.gz'),
        alignments: file('*.sto.gz', optional: true),
        target_summary: file('*.tbl.gz', optional: true),
        domain_summary: file('*.domtbl.gz', optional: true),
    )

    script:
    def args = hmmer_jackhmmer_args ?: ''
    def prefix = output_prefix ?: id
    def alignment = write_align ? "-A ${prefix}.sto" : ''
    def target_summary_flag = write_target ? "--tblout ${prefix}.tbl" : ''
    def domain_summary_flag = write_domain ? "--domtblout ${prefix}.domtbl" : ''
    """
    jackhmmer \\
        ${args} \\
        --cpu ${task.cpus} \\
        -o ${prefix}.txt \\
        ${alignment} \\
        ${target_summary_flag} \\
        ${domain_summary_flag} \\
        ${fasta} \\
        ${seqdb}

    gzip --no-name *.txt \\
        ${write_align ? '*.sto' : ''} \\
        ${write_target ? '*.tbl' : ''} \\
        ${write_domain ? '*.domtbl' : ''}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.txt"
    ${write_align ? "touch ${prefix}.sto" : ''} \\
    ${write_target ? "touch ${prefix}.tbl" : ''} \\
    ${write_domain ? "touch ${prefix}.domtbl" : ''}

    gzip --no-name *.txt \\
        ${write_align ? '*.sto' : ''} \\
        ${write_target ? '*.tbl' : ''} \\
        ${write_domain ? '*.domtbl' : ''}
    """
}
