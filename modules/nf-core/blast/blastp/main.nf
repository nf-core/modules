// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLAST_BLASTP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        out_ext: String,
        blast_blastp_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        xml: file("*.xml*", optional: true),
        tsv: file("*.tsv*", optional: true),
        csv: file("*.csv*", optional: true)
    )

    script:
    def args = blast_blastp_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.extension == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"
    def uncompress_input = is_compressed ? "gzip -c -d ${fasta} > ${fasta_name}" : ''

    def ext = out_ext
    def outfmt = 6
    if ( "${ext}" ==~ /^xml(\.gz)?$/ ) {
        outfmt = 5
    } else if ( "${ext}" ==~ /^tsv(\.gz)?$/ ) {
        outfmt = 6
    } else if ( "${ext}" ==~ /^csv(\.gz)?$/ ) {
        outfmt = 10
    } else {
        ext = 'tsv'
        outfmt = 6
        log.warn("Unknown output file format provided (${ext}): selecting BLAST default of tabular BLAST output (tsv)")
    }

    def out_ext_sans_gz = "${ext}".replaceFirst(/\.gz$/, '')
    def compress_output = "${ext}" ==~ /^\w+\.gz$/ ? "gzip ${prefix}.${out_ext_sans_gz}" : ''

    """
    ${uncompress_input}

    DB=`find -L ./ -name "*.phr" | sed 's/\\.phr\$//'`
    blastp \\
        -query ${fasta_name} \\
        -out ${prefix}.${out_ext_sans_gz} \\
        -db \$DB \\
        -num_threads ${task.cpus} \\
        -outfmt ${outfmt} \\
        ${args}

    ${compress_output}

    """

    stub:
    def prefix = output_prefix ?: id

    def ext = out_ext
    def outfmt = 6
    if ( "${ext}" ==~ /^xml(\.gz)?$/ ) {
        outfmt = 5
    } else if ( "${ext}" ==~ /^tsv(\.gz)?$/ ) {
        outfmt = 6
    } else if ( "${ext}" ==~ /^csv(\.gz)?$/ ) {
        outfmt = 10
    } else {
        ext = 'tsv'
        outfmt = 6
        log.warn("Unknown output file format provided (${ext}): selecting BLAST default of tabular BLAST output (tsv)")
    }

    def out_ext_sans_gz = "${ext}".replaceFirst(/\.gz$/, '')
    def compress_output = "${ext}" ==~ /^\w+\.gz$/ ? "gzip ${prefix}.${out_ext_sans_gz}" : ''

    """
    touch ${prefix}.${out_ext_sans_gz}

    ${compress_output}

    """
}
