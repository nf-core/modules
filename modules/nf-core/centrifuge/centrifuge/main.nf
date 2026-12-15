// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CENTRIFUGE_CENTRIFUGE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: Path,
        save_unaligned: Boolean,
        save_aligned: Boolean,
        centrifuge_centrifuge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file('*report.txt'),
        results: file('*results.txt'),
        sam: file('*.{sam,tab}', optional: true),
        fastq_mapped: files('*.mapped.fastq*.gz', optional: true),
        fastq_unmapped: files('*.unmapped.fastq*.gz', optional: true),
    )

    script:
    def args = centrifuge_centrifuge_args ?: ''
    def prefix = output_prefix ?: id
    def paired = single_end ? "-U ${reads.join(' ')}" : "-1 ${reads[0]} -2 ${reads[1]}"
    def unaligned = ''
    def aligned = ''
    if (single_end) {
        unaligned = save_unaligned ? "--un-gz ${prefix}.unmapped.fastq.gz" : ''
        aligned = save_aligned ? "--al-gz ${prefix}.mapped.fastq.gz" : ''
    }
    else {
        unaligned = save_unaligned ? "--un-conc-gz ${prefix}.unmapped.fastq.gz" : ''
        aligned = save_aligned ? "--al-conc-gz ${prefix}.mapped.fastq.gz" : ''
    }
    """
    ## we add "-no-name ._" to ensure silly Mac OSX metafiles files aren't included
    db_name=`find -L ${db} -name "*.1.cf" -not -name "._*"  | sed 's/\\.1.cf\$//'`

    ## make a directory for placing the pipe files in somewhere other than default /tmp
    ## otherwise get pipefile name clashes when multiple centrifuge runs on same node
    ## use /tmp at the same time
    mkdir ./temp

    centrifuge \\
        -x \$db_name \\
        --temp-directory ./temp \\
        -p ${task.cpus} \\
        ${paired} \\
        --report-file ${prefix}.report.txt \\
        -S ${prefix}.results.txt \\
        ${unaligned} \\
        ${aligned} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.report.txt
    touch ${prefix}.results.txt
    touch ${prefix}.sam
    echo "" | gzip > ${prefix}.unmapped.fastq.gz
    echo "" | gzip > ${prefix}.mapped.fastq.gz
    """
}
