// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process XENGSORT_CLASSIFY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        hash: Path,
        info: Path,
        mode: String,
        xengsort_classify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        host: files("*-host*.fq.gz", optional: true),
        graft: files("*-graft*.fq.gz", optional: true),
        both: files("*-both*.fq.gz", optional: true),
        neither: files("*-neither*.fq.gz", optional: true),
        ambiguous: files("*-ambiguous*.fq.gz", optional: true),
    )

    script:
    def args = xengsort_classify_args ?: ''
    def prefix = output_prefix ?: id
    def input_reads = single_end ? "--fastq ${reads.join(' ')}" : "--fastq ${reads[0]} --pairs ${reads[1]}"
    def index_base = hash.baseName
    """
    xengsort classify \
        --index ${index_base} \
        ${input_reads} \
        --out ${prefix} \
        --mode ${mode} \
        --compression gz \
        --threads ${task.cpus} \
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    if (single_end) {
        """
        echo "" | gzip > ${prefix}-host.fq.gz
        echo "" | gzip > ${prefix}-graft.fq.gz
        echo "" | gzip > ${prefix}-both.fq.gz
        echo "" | gzip > ${prefix}-neither.fq.gz
        echo "" | gzip > ${prefix}-ambiguous.fq.gz
        """
    }
    else {
        """
        echo "" | gzip > ${prefix}-host.1.fq.gz
        echo "" | gzip > ${prefix}-host.2.fq.gz
        echo "" | gzip > ${prefix}-graft.1.fq.gz
        echo "" | gzip > ${prefix}-graft.2.fq.gz
        echo "" | gzip > ${prefix}-both.1.fq.gz
        echo "" | gzip > ${prefix}-both.2.fq.gz
        echo "" | gzip > ${prefix}-neither.1.fq.gz
        echo "" | gzip > ${prefix}-neither.2.fq.gz
        echo "" | gzip > ${prefix}-ambiguous.1.fq.gz
        echo "" | gzip > ${prefix}-ambiguous.2.fq.gz
        """
    }
}
