// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ADAPTERREMOVAL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        adapterlist: Path?,
        adapterremoval_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        singles_truncated: file("${prefix}.truncated.fastq.gz", optional: true),
        discarded: file("${prefix}.discarded.fastq.gz", optional: true),
        paired_truncated: files("${prefix}.pair?.truncated.fastq.gz", optional: true),
        collapsed: file("${prefix}.collapsed.fastq.gz", optional: true),
        collapsed_truncated: file("${prefix}.collapsed.truncated.fastq.gz", optional: true),
        paired_interleaved: file("${prefix}.paired.fastq.gz", optional: true),
        settings: file('*.settings'),
    )

    script:
    def args = adapterremoval_args ?: ''
    prefix = output_prefix ?: id
    def list = adapterlist ? "--adapter-list ${adapterlist}" : ""

    if (single_end) {
        """
        AdapterRemoval  \\
            --file1 ${reads.join(' ')} \\
            ${args} \\
            ${list} \\
            --basename ${prefix} \\
            --threads ${task.cpus} \\
            --seed 42 \\
            --gzip

        ensure_fastq() {
            if [ -f "\${1}" ]; then
                mv "\${1}" "\${1::-3}.fastq.gz"
            fi

        }

        ensure_fastq '${prefix}.truncated.gz'
        ensure_fastq '${prefix}.discarded.gz'
        """
    }
    else {
        """
        AdapterRemoval  \\
            --file1 ${reads[0]} \\
            --file2 ${reads[1]} \\
            ${args} \\
            ${list} \\
            --basename ${prefix} \\
            --threads ${task.cpus} \\
            --seed 42 \\
            --gzip

        ensure_fastq() {
            if [ -f "\${1}" ]; then
                mv "\${1}" "\${1::-3}.fastq.gz"
            fi

        }

        ensure_fastq '${prefix}.truncated.gz'
        ensure_fastq '${prefix}.discarded.gz'
        ensure_fastq '${prefix}.pair1.truncated.gz'
        ensure_fastq '${prefix}.pair2.truncated.gz'
        ensure_fastq '${prefix}.collapsed.gz'
        ensure_fastq '${prefix}.collapsed.truncated.gz'
        ensure_fastq '${prefix}.paired.gz'
        """
    }

    stub:
    def args = adapterremoval_args ?: ''
    prefix = output_prefix ?: id
    def collapse_cmd = args.contains('--collapse')

    """
    echo ${args}

    touch '${prefix}.settings'
    echo | gzip > '${prefix}.truncated.fastq.gz'
    echo | gzip > '${prefix}.discarded.fastq.gz'

    if [ "${single_end}" = false ]; then
        echo | gzip > '${prefix}.pair1.truncated.fastq.gz'
        echo | gzip > '${prefix}.pair2.truncated.fastq.gz'
        echo | gzip > '${prefix}.paired.fastq.gz'

        if [ "${collapse_cmd}" = true ]; then
            echo | gzip > '${prefix}.collapsed.truncated.fastq.gz'
            echo | gzip > '${prefix}.collapsed.fastq.gz'
        fi
    fi
    """
}
