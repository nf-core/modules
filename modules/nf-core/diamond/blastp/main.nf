// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DIAMOND_BLASTP {
    tag "${id}.${db_id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db_id: String,
        db: Path,
        outfmt: Integer,
        blast_columns: String?,
        diamond_blastp_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db_id: db_id,
        blast: file('*.{blast,blast.gz}', optional: true),
        xml: file('*.{xml,xml.gz}', optional: true),
        txt: file('*.{txt,txt.gz}', optional: true),
        daa: file('*.{daa,daa.gz}', optional: true),
        sam: file('*.{sam,sam.gz}', optional: true),
        tsv: file('*.{tsv,tsv.gz}', optional: true),
        paf: file('*.{paf,paf.gz}', optional: true),
    )

    script:
    def args = diamond_blastp_args ?: ''
    prefix = output_prefix ?: "${id}.${db_id}"

    def columns = blast_columns ? blast_columns : ''
    def fmt = outfmt
    def out_ext = ""

    if (fmt == 0) {
        out_ext = "blast"
    }
    else if (fmt == 5) {
        out_ext = "xml"
    }
    else if (fmt == 6) {
        out_ext = "txt"
    }
    else if (fmt == 100) {
        out_ext = "daa"
    }
    else if (fmt == 101) {
        out_ext = "sam"
    }
    else if (fmt == 102) {
        out_ext = "tsv"
    }
    else if (fmt == 103) {
        out_ext = "paf"
    }
    else {
        log.warn("Unknown output file format provided (${fmt}): selecting DIAMOND default of tabular BLAST output (txt)")
        fmt = 6
        out_ext = 'txt'
    }

    if (args ==~ /(?s).*--compress\s+1.*/) {
        out_ext += '.gz'
    }

    """
    diamond \\
        blastp \\
        --threads ${task.cpus} \\
        --db ${db} \\
        --query ${fasta} \\
        --outfmt ${fmt} ${columns} \\
        ${args} \\
        --out ${prefix}.${out_ext}
    """

    stub:
    def args = diamond_blastp_args ?: ''
    prefix = output_prefix ?: id

    def fmt = outfmt
    def out_ext = ""

    if (fmt == 0) {
        out_ext = "blast"
    }
    else if (fmt == 5) {
        out_ext = "xml"
    }
    else if (fmt == 6) {
        out_ext = "txt"
    }
    else if (fmt == 100) {
        out_ext = "daa"
    }
    else if (fmt == 101) {
        out_ext = "sam"
    }
    else if (fmt == 102) {
        out_ext = "tsv"
    }
    else if (fmt == 103) {
        out_ext = "paf"
    }
    else {
        log.warn("Unknown output file format provided (${fmt}): selecting DIAMOND default of tabular BLAST output (txt)")
        fmt = 6
        out_ext = 'txt'
    }

    if (args ==~ /(?s).*--compress\s+1.*/) {
        out_ext += '.gz'
    }

    """
    touch ${prefix}.${out_ext}
    """
}
