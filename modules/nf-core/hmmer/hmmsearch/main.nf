// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.


nextflow.enable.types = true

process HMMER_HMMSEARCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hmmfile: Path,
        seqdb: Path,
        write_align: Boolean,
        write_target: Boolean,
        write_domain: Boolean,
        hmmer_hmmsearch_args: String?,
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
    def args = hmmer_hmmsearch_args ?: ''
    def prefix = output_prefix ?: id
    def output = "${prefix}.txt"
    def alignment = write_align ? "-A ${prefix}.sto" : ''
    def target_summary = write_target ? "--tblout ${prefix}.tbl" : ''
    def domain_summary = write_domain ? "--domtblout ${prefix}.domtbl" : ''
    def to_gzip = ["${prefix}.txt"] + (write_align ? ["${prefix}.sto"] : []) + (write_target ? ["${prefix}.tbl"] : []) + (write_domain ? ["${prefix}.domtbl"] : [])
    """
    hmmsearch \\
        ${args} \\
        --cpu ${task.cpus} \\
        -o ${output} \\
        ${alignment} \\
        ${target_summary} \\
        ${domain_summary} \\
        ${hmmfile} \\
        ${seqdb}

    ${to_gzip ? "gzip --no-name ${to_gzip.join(' ')}" : ''}
    """

    stub:
    def prefix = output_prefix ?: id
    def to_gzip = ["${prefix}.txt"] + (write_align ? ["${prefix}.sto"] : []) + (write_target ? ["${prefix}.tbl"] : []) + (write_domain ? ["${prefix}.domtbl"] : [])
    """
    ${to_gzip ? "touch ${to_gzip.join(' ')}" : ''}

    ${to_gzip ? "gzip --no-name ${to_gzip.join(' ')}" : ''}
    """
}
