// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLUSTALO_ALIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        tree: Path?,
        hmm_in: Path?,
        hmm_batch: Path?,
        profile1: Path?,
        profile2: Path?,
        compress: Boolean,
        clustalo_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("*.aln{.gz,}"),
    )

    script:
    def args = clustalo_align_args ?: ''
    def prefix = output_prefix ?: id
    def options_tree = tree != null ? "--guidetree-in=${tree}" : ""
    def fhmm_in = hmm_in != null ? "--hmm-in=${hmm_in}" : ""
    def fhmm_batch = hmm_batch != null ? "--hmm-batch=${hmm_batch}" : ""
    def fprofile1 = profile1 != null ? "--profile1=${profile1}" : ""
    def fprofile2 = profile2 != null ? "--profile2=${profile2}" : ""
    def write_output = compress ? "--force -o >(pigz -cp ${task.cpus} > ${prefix}.aln.gz) && wait \$!" : "-o ${prefix}.aln"
    // The shell does not wait for a process substitution: without wait the task can end before pigz
    // has finished, leaving a truncated .aln.gz. --force lets clustalo open the existing /dev/fd/<id> path.
    """
    clustalo \
        -i ${fasta} \
        ${options_tree} \
        ${fhmm_in} \
        ${fhmm_batch} \
        ${fprofile1} \
        ${fprofile2} \
        --threads=${task.cpus} \
        ${args} \
        ${write_output}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.aln${compress ? '.gz' : ''}
    """
}
