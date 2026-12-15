// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DIAMOND_BLASTX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        out_ext: String,
        blast_columns: String?,
        diamond_blastx_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        blast: file('*.blast', optional: true),
        xml: file('*.xml', optional: true),
        txt: file('*.txt', optional: true),
        daa: file('*.daa', optional: true),
        sam: file('*.sam', optional: true),
        tsv: file('*.tsv', optional: true),
        paf: file('*.paf', optional: true),
        log: file('*.log'),
    )

    script:
    def args = diamond_blastx_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.extension == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"
    def columns = blast_columns ? blast_columns : ''
    def ext = out_ext
    def outfmt = 6
    if (ext == 'blast') {
        outfmt = 0
    }
    else if (ext == 'xml') {
        outfmt = 5
    }
    else if (ext == 'txt') {
        outfmt = 6
    }
    else if (ext == 'daa') {
        outfmt = 100
    }
    else if (ext == 'sam') {
        outfmt = 101
    }
    else if (ext == 'tsv') {
        outfmt = 102
    }
    else if (ext == 'paf') {
        outfmt = 103
    }
    else {
        outfmt = 6
        ext = 'txt'
        log.warn("Unknown output file format provided (${ext}): selecting DIAMOND default of tabular BLAST output (txt)")
    }
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    DB=`find -L ./ -name "*.dmnd" | sed 's/\\.dmnd\$//'`

    diamond \\
        blastx \\
        --threads ${task.cpus} \\
        --db \$DB \\
        --query ${fasta_name} \\
        --outfmt ${outfmt} ${columns} \\
        ${args} \\
        --out ${prefix}.${ext} \\
        --log

    mv diamond.log ${prefix}.log
    """

    stub:
    def args = diamond_blastx_args ?: ''
    def prefix = output_prefix ?: id
    def ext = out_ext
    def outfmt = 6
    if (ext == 'blast') {
        outfmt = 0
    }
    else if (ext == 'xml') {
        outfmt = 5
    }
    else if (ext == 'txt') {
        outfmt = 6
    }
    else if (ext == 'daa') {
        outfmt = 100
    }
    else if (ext == 'sam') {
        outfmt = 101
    }
    else if (ext == 'tsv') {
        outfmt = 102
    }
    else if (ext == 'paf') {
        outfmt = 103
    }
    else {
        outfmt = 6
        ext = 'txt'
        log.warn("Unknown output file format provided (${ext}): selecting DIAMOND default of tabular BLAST output (txt)")
    }

    """
    echo "${args}"
    touch ${prefix}.${ext}
    touch ${prefix}.log
    """
}
