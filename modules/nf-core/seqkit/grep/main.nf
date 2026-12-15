// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_GREP {
    tag id
    label 'process_low'


    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequence: Path,
        pattern: Path?,
        out_ext: String?,
        seqkit_grep_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        filter: file("*.{fa,fq,fa.gz,fq.gz}"),
    )

    script:
    def args = seqkit_grep_args ?: ''
    def prefix = output_prefix ?: id
    def compression_suffix = sequence.extension == "gz" ? ".gz" : ""
    // fasta or fastq. Exact pattern match .fasta or .fa suffix with optional .gz (gzip) suffix
    def output_type = out_ext ?: ("${sequence}" ==~ /(.*f[astn]*a(.gz)?$)/ ? "fa" : "fq")
    def suffix = output_type + compression_suffix
    def pattern_file = pattern ? "-f ${pattern}" : ""
    """
    seqkit \\
        grep \\
        ${args} \\
        --threads ${task.cpus} \\
        ${pattern_file} \\
        ${sequence} \\
        -o ${prefix}.${suffix} \\
    """

    stub:
    def args = seqkit_grep_args ?: ''
    def prefix = output_prefix ?: id
    def compression_suffix = sequence.extension == "gz" ? ".gz" : ""
    // fasta or fastq. Exact pattern match .fasta or .fa suffix with optional .gz (gzip) suffix
    def output_type = out_ext ?: ("${sequence}" ==~ /(.*f[astn]*a(.gz)?$)/ ? "fa" : "fq")
    def suffix = output_type + compression_suffix
    """
    echo ${args}

    if [ "${compression_suffix}" = ".gz" ]; then
        echo "" | gzip > ${prefix}.${suffix}
    else
        touch ${prefix}.${suffix}
    fi
    """
}
