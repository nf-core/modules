// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FQ_SUBSAMPLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: List<Path>,
        fq_subsample_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*.fastq.gz"),
    )

    script:
    /* args requires:
    --probability <f64>: Probability read is kept, between 0 and 1. Mutually exclusive with record-count.
    --record-count <u64>: Number of records to keep. Mutually exclusive with probability
     */
    def args = fq_subsample_args ?: ''
    def prob_exists = args =~ /-p|--probability/
    def nrec_exists = args =~ /-n|--record-count/
    if (!(prob_exists || nrec_exists)) {
        error("FQ/SUBSAMPLE requires --probability (-p) or --record-count (-n) specified in fq_subsample_args!")
    }
    def prefix = output_prefix ?: id
    def n_fastq = fastq.size()
    def fastq1_output = ""
    def fastq2_output = ""
    if (n_fastq == 1) {
        fastq1_output = "--r1-dst ${prefix}.fastq.gz"
        fastq2_output = ""
    }
    else if (n_fastq == 2) {
        fastq1_output = "--r1-dst ${prefix}_R1.fastq.gz"
        fastq2_output = "--r2-dst ${prefix}_R2.fastq.gz"
    }
    else {
        error("FQ/SUBSAMPLE only accepts 1 or 2 FASTQ files!")
    }
    """
    fq subsample \\
        ${args} \\
        ${fastq.join(' ')} \\
        ${fastq1_output} \\
        ${fastq2_output}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip >  ${prefix}_R1.fastq.gz
    echo "" | gzip >  ${prefix}_R2.fastq.gz
    """
}
