nextflow.enable.types = true

process HGTSITE_CALL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        index: Path?,
        classifications: Path,
        host_taxid: String,
        save_bed: Boolean,
        save_vcf: Boolean,
        save_multiqc: Boolean,
        hgtsite_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        bed: file("*.bed", optional: true),
        vcf: file("*.vcf.gz", optional: true),
        tbi: file("*.vcf.gz.tbi", optional: true),
        multiqc: file("*_mqc.json", optional: true),
    )

    script:
    def args = hgtsite_call_args ?: ''
    def prefix = output_prefix ?: id
    def bed_option = save_bed ? "--bed ${prefix}.bed" : ""
    def vcf_option = save_vcf ? "--vcf ${prefix}.vcf.gz" : ""
    def multiqc_option = save_multiqc ? "--multiqc ${prefix}_mqc.json" : ""
    """
    hgt-site call \\
        --bam ${alignment} \\
        --classifications ${classifications} \\
        --host-taxid ${host_taxid} \\
        --threads ${task.cpus} \\
        --sample-name ${prefix} \\
        ${bed_option} \\
        ${vcf_option} \\
        ${multiqc_option} \\
        -o ${prefix}.tsv \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    // One representative line per file rather than an empty one, so the stub
    // resembles the real output. gzip -n keeps the timestamp out, which would
    // otherwise change the checksum on every run.
    def bed_stub = save_bed ? "printf 'chr1\\t1000\\t1200\\ttaxid_562\\t12\\t.\\n' > ${prefix}.bed" : ""
    def vcf_stub = save_vcf ? "printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' | gzip -n > ${prefix}.vcf.gz" : ""
    def multiqc_stub = save_multiqc ? "echo '{\"id\": \"hgt_site\"}' > ${prefix}_mqc.json" : ""
    """
    printf 'chrom\\tstart\\tend\\n' > ${prefix}.tsv
    ${bed_stub}
    ${vcf_stub}
    ${multiqc_stub}
    """
}
