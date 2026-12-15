nextflow.enable.types = true

process CCNV_PREDICT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path?,
        reads_index: Path?,
        ccnv: Path?,
        ccnv_reference: Path,
        fasta: Path?,
        fai: Path?,
        mappability: Path?,
        gc_content: Path?,
        gc_content_index: Path?,
        ccnv_predict_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        qc_json: file("*_qc.json"),
        plot_html: file("*_plot.html", optional: true),
        bins_bed: tuple(file("*_bins.bed.gz"), files("*_bins.bed.gz.{tbi,csi}")),
        segments_bed: tuple(file("*_segments.bed.gz"), files("*_segments.bed.gz.{tbi,csi}")),
        calls_bed: tuple(file("*_calls.bed.gz"), files("*_calls.bed.gz.{tbi,csi}")),
        bins_vcf: file("*_bins.vcf.gz", optional: true) ? tuple(file("*_bins.vcf.gz"), files("*_bins.vcf.gz.{tbi,csi}", optional: true)) : null,
        segments_vcf: file("*_segments.vcf.gz", optional: true) ? tuple(file("*_segments.vcf.gz"), files("*_segments.vcf.gz.{tbi,csi}", optional: true)) : null,
        calls_vcf: file("*_calls.vcf.gz", optional: true) ? tuple(file("*_calls.vcf.gz"), files("*_calls.vcf.gz.{tbi,csi}", optional: true)) : null,
    )

    script:
    def args = ccnv_predict_args ?: ''
    def prefix = output_prefix ?: id
    def input_cmd = ccnv ?: reads
    def fasta_cmd = fasta ? "--fasta ${fasta}" : ""
    def mappability_cmd = mappability ? "--mappability ${mappability}" : ""
    def gc_cmd = gc_content ? "--gc ${gc_content}" : ""

    if (!reads_index && !ccnv) {
        error("CCNV_PREDICT: Missing reads index file")
    }

    """
    ccnv predict \\
        ${args} \\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${gc_cmd} \\
        ${mappability_cmd} \\
        ${fasta_cmd} \\
        ${input_cmd} \\
        ${ccnv_reference}
    """

    stub:
    def args = ccnv_predict_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}_qc.json
    echo "" | gzip > ${prefix}_bins.bed.gz
    touch ${prefix}_bins.bed.gz.tbi
    touch ${prefix}_bins.bed.gz.csi
    echo "" | gzip >  ${prefix}_calls.bed.gz
    touch ${prefix}_calls.bed.gz.tbi
    touch ${prefix}_calls.bed.gz.csi
    echo "" | gzip > ${prefix}_calls.vcf.gz
    touch ${prefix}_calls.vcf.gz.tbi
    touch ${prefix}_calls.vcf.gz.csi
    touch ${prefix}_bins.vcf.gz.tbi
    touch ${prefix}_bins.vcf.gz.csi
    touch ${prefix}_plot.html
    echo "" | gzip >  ${prefix}_segments.bed.gz
    touch ${prefix}_segments.bed.gz.tbi
    touch ${prefix}_segments.bed.gz.csi
    echo "" | gzip > ${prefix}_segments.vcf.gz
    touch ${prefix}_segments.vcf.gz.tbi
    touch ${prefix}_segments.vcf.gz.csi
    """
}
