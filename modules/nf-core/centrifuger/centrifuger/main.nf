// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CENTRIFUGER_CENTRIFUGER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: Path,
        barcode: Path?,
        umi: Path?,
        save_unclassified: Boolean,
        save_classified: Boolean,
        centrifuger_centrifuger_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        classification_file: file("*.tsv"),
        fastq_classified: files("*.classified*.fq.gz", optional: true),
        fastq_unclassified: files("*.unclassified*.fq.gz", optional: true),
    )

    script:
    def args = centrifuger_centrifuger_args ?: ''
    def prefix = output_prefix ?: id
    def paired = single_end ? "-u ${reads.join(' ')}" : "-1 ${reads[0]} -2 ${reads[1]}"
    // Optional outputs
    def unclassified_arg = save_unclassified ? "--un ${prefix}.unclassified" : ""
    def classified_arg = save_classified ? "--cl ${prefix}.classified" : ""
    def barcode_arg = barcode ? "--barcode ${barcode}" : ""
    def umi_arg = umi ? "--UMI ${umi}" : ""

    """
    db_name=`find -L . -name "*.1.cfr" -not -name "._*"  | sed 's/\\.1.cfr\$//'`

    centrifuger \\
        -x \$db_name \\
        ${paired} \\
        ${unclassified_arg} \\
        ${classified_arg} \\
        ${barcode_arg} \\
        ${umi_arg} \\
        -t ${task.cpus} \\
        ${args} > ${prefix}.tsv
    """

    stub:
    def args = centrifuger_centrifuger_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    ## main output
    touch ${prefix}.tsv

    ## Optional outputs
    if ${save_unclassified}; then
        if ${single_end}; then
            echo "" | gzip >  ${prefix}.unclassified.fq.gz
        else
            echo "" | gzip > ${prefix}.unclassified_1.fq.gz
            echo "" | gzip > ${prefix}.unclassified_2.fq.gz
        fi
    fi

    if ${save_classified}; then
        if ${single_end}; then
            echo "" | gzip  > ${prefix}.classified.fq.gz
        else
           echo "" | gzip > ${prefix}.classified_1.fq.gz
           echo "" | gzip > ${prefix}.classified_2.fq.gz
        fi
    fi
    """
}
