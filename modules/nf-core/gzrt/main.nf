// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GZRT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastqgz: List<Path>,
        gzrt_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        recovered: files("${prefix}*.fastq.gz"),
    )

    script:
    def args = gzrt_args ?: ''
    prefix = output_prefix ?: "${id}_recovered"
    fastqgz.each { fq ->
        if (fq.extension != "gz") {
            error("GZRT works with .gz files only. Offending file: ${fq}")
        }

        if ((single_end && fq.name == "${prefix}.fastq.gz") || (!single_end && (fq.name == "${prefix}_1.fastq.gz" || fq.name == "${prefix}_2.fastq.gz"))) {
            error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
        }
    }

    """
    if [ "${single_end}" == true ]; then
        gzrecover ${args} -p ${fastqgz.join(' ')} | gzip > ${prefix}.fastq.gz

        if [ -e "${prefix}.fastq.gz" ] && [ ! -s "${prefix}.fastq.gz" ]; then
            echo "" | gzip > ${prefix}.fastq.gz
        fi
    else
        gzrecover ${args} -p ${fastqgz[0]} | gzip > ${prefix}_1.fastq.gz
        gzrecover ${args} -p ${fastqgz[1]} | gzip > ${prefix}_2.fastq.gz

        if [ -e "${prefix}_1.fastq.gz" ] && [ ! -s "${prefix}_1.fastq.gz" ]; then
            echo "" | gzip > ${prefix}_1.fastq.gz
        fi

        if [ -e "${prefix}_2.fastq.gz" ] && [ ! -s "${prefix}_2.fastq.gz" ]; then
            echo "" | gzip > ${prefix}_2.fastq.gz
        fi
    fi
    """

    stub:
    prefix = output_prefix ?: "${id}_recovered"
    fastqgz.each { fq ->
        if (fq.extension != "gz") {
            error("GZRT works with .gz files only. Offending file: ${fq}")
        }

        if ((single_end && fq.name == "${prefix}.fastq.gz") || (!single_end && (fq.name == "${prefix}_1.fastq.gz" || fq.name == "${prefix}_2.fastq.gz"))) {
            error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
        }
    }
    """
    if [ "${single_end}" == true ]; then
        echo "" | gzip > ${prefix}.fastq.gz
    else
        echo "" | gzip > ${prefix}_1.fastq.gz
        echo "" | gzip > ${prefix}_2.fastq.gz
    fi
    """
}
