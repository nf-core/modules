// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTQC {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fastqc_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reads, '?/*'

    output:
    record(
        id: id,
        html: files("*.html"),
        zip: files("*.zip"),
    )

    script:
    def args = fastqc_args ?: ''
    def prefix = output_prefix ?: id
    // Make list of old name and new name pairs to use for renaming in the bash while loop
    def old_new_pairs = reads.size() == 1 ? [["${reads[0]}", "${prefix}.${reads[0].extension}"]] : (0..<reads.size()).collect { index -> ["${reads[index]}", "${prefix}_${index + 1}.${reads[index].extension}"] }.toList()
    def rename_to = old_new_pairs.collect { pair -> pair.join(' ') }.join(' ')
    def renamed_files = old_new_pairs.collect { pair -> pair[1] }.join(' ')

    // The total amount of allocated RAM by FastQC is equal to the number of threads defined (--threads) time the amount of RAM defined (--memory)
    // https://github.com/s-andrews/FastQC/blob/1faeea0412093224d7f6a07f777fad60a5650795/fastqc#L211-L222
    // Dividing the task.memory by task.cpus allows to stick to requested amount of RAM in the label
    def memory_in_mb = task.memory
        ? task.memory.toMega().intdiv(task.cpus)
        : null
    // FastQC memory value allowed range (100 - 25600)
    def fastqc_memory = memory_in_mb > 25600 ? 25600 : (memory_in_mb < 100 ? 100 : memory_in_mb)
    def fastqc_memory_arg = fastqc_memory ? "--memory ${fastqc_memory}" : ''

    """
    printf "%s %s\\n" ${rename_to} | while read old_name new_name; do
        [ -f "\${new_name}" ] || ln -s \$old_name \$new_name
    done

    fastqc \\
        ${args} \\
        --threads ${task.cpus} \\
        ${fastqc_memory_arg} \\
        ${renamed_files}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.html
    touch ${prefix}.zip
    """
}
