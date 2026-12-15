// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ULTRAPLEX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        barcode_file: Path,
        ultraplex_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*_matched.fastq.gz"),
        no_match_fastq: files("*_no_match_*.fastq.gz", optional: true),
        report: file("*.log"),
    )

    script:
    def args = ultraplex_args ?: ''
    def prefix = output_prefix ?: id
    def input2 = reads.toList().size() > 1 ? "--input_2 ${reads[1]}" : ""

    """
    ultraplex \\
        --inputfastq ${reads[0]} \\
        ${input2} \\
        --barcodes ${barcode_file} \\
        --threads ${task.cpus} \\
        --outputprefix ${prefix} \\
        ${args}

    ## rename the matched files to be able to emit only the matched files
    MATCHES=\$( find . -type f -name '*.fastq.gz' ! -name '*_no_match_*.fastq.gz' )
    for MATCH in \$MATCHES; do
        mv \$MATCH \${MATCH/.fastq.gz/_matched.fastq.gz}
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ultraplex_${prefix}_Sample1_Fwd_matched.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_Sample1_Rev_matched.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_Sample2_Fwd_matched.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_Sample2_Rev_matched.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_no_match_Fwd.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_no_match_Rev.fastq.gz

    touch ultraplex.log
    """
}
