// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CAT_FASTQ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        output_prefix: String?
    )

    stage:
    stageAs reads, 'input*/*'

    output:
    record(
        id: id,
        reads: files("*.merged.fastq.gz"),
    )

    script:
    def prefix = output_prefix ?: id
    def readList = reads.collect { item -> "${item}" }.toList()
    def compress = readList[0]?.endsWith('.gz') ? '' : '| gzip'
    if (single_end) {
        if (readList.size() >= 1) {
            """
            cat ${readList.join(' ')} ${compress} > ${prefix}.merged.fastq.gz
            """
        }
        else {
            error("Could not find any FASTQ files to concatenate in the process input")
        }
    }
    else {
        if (readList.size() >= 2) {
            def read1 = (0..<readList.size()).findAll { ix -> ix % 2 == 0 }.collect { ix -> readList[ix] }
            def read2 = (0..<readList.size()).findAll { ix -> ix % 2 == 1 }.collect { ix -> readList[ix] }
            """
            cat ${read1.join(' ')} ${compress} > ${prefix}_1.merged.fastq.gz
            cat ${read2.join(' ')} ${compress} > ${prefix}_2.merged.fastq.gz
            """
        }
        else {
            error("Could not find any FASTQ file pairs to concatenate in the process input")
        }
    }

    stub:
    def prefix = output_prefix ?: id
    def readList = reads.collect { item -> "${item}" }.toList()
    if (single_end) {
        if (readList.size() >= 1) {
            """
            echo "" | gzip > ${prefix}.merged.fastq.gz
            """
        }
        else {
            error("Could not find any FASTQ files to concatenate in the process input")
        }
    }
    else {
        if (readList.size() >= 2) {
            """
            echo "" | gzip > ${prefix}_1.merged.fastq.gz
            echo "" | gzip > ${prefix}_2.merged.fastq.gz
            """
        }
        else {
            error("Could not find any FASTQ file pairs to concatenate in the process input")
        }
    }
}
