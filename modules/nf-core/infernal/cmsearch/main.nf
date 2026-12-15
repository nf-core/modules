// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process INFERNAL_CMSEARCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cmfile: Path,
        seqdb: Path,
        write_align: Boolean,
        write_target: Boolean,
        infernal_cmsearch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file('*.txt.gz'),
        alignments: file('*.sto.gz', optional: true),
        target_summary: file('*.tbl.gz', optional: true)
    )

    script:
    def args        = infernal_cmsearch_args ?: ''
    def prefix      = output_prefix ?: id
    def outputs     = "${prefix}.txt"
    def alignment   = write_align     ? "-A ${prefix}.sto" : ''
    def target_tbl  = write_target    ? "--tblout ${prefix}.tbl" : ''
    def seqdb_input = "${seqdb}".replaceFirst(/\.gz$/, '')
    def gunzip      = seqdb.extension == "gz" ? "gunzip -c ${seqdb} > ${seqdb_input}" : ""
    def cleanup     = seqdb.extension == "gz" ? "rm ${seqdb_input}" : ""
    """
    ${gunzip}

    cmsearch \\
        ${args} \\
        --cpu ${task.cpus} \\
        -o ${outputs} \\
        ${alignment} \\
        ${target_tbl} \\
        ${cmfile} \\
        ${seqdb_input}

    gzip --no-name *.txt \\
        ${write_align ? '*.sto' : ''} \\
        ${write_target ? '*.tbl' : ''}

    ${cleanup}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.txt.gz
    ${write_align  ? "echo '' | gzip > ${prefix}.sto.gz" : ''}
    ${write_target ? "echo '' | gzip > ${prefix}.tbl.gz" : ''}
    """
}
