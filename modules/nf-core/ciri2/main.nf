// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CIRI2 {
    tag id
    label 'process_single'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        fasta: Path?,
        annotation: Path?,
        ref_dir: Path?,
        ciri2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        circrna: file("*.txt"),
        log: file("*.txt.log", optional: true),
        error_log: file("CIRIerror.log", optional: true),
    )

    script:
    def args = ciri2_args ?: ''
    def prefix = output_prefix ?: id
    def cram_ref = fasta ? "-T ${fasta}" : ""
    def anno = annotation ? "--anno ${annotation}" : ""
    def reference = fasta ? "--ref_file ${fasta}" : "--ref_dir ${ref_dir}"

    if (input.extension == 'cram' && !fasta) {
        error("CIRI2 module: a reference fasta is required when input is a CRAM file")
    }

    def is_sam = input.extension == 'sam'
    def sam_file = is_sam ? input.name : "${prefix}.sam"
    def convert_cmd = is_sam ? '' : "samtools view -h ${cram_ref} ${input} > ${sam_file}"
    def cleanup_cmd = is_sam ? '' : "rm ${sam_file}"
    """
    ${convert_cmd}
    CIRI2.pl \\
        --in ${sam_file} \\
        --out ${prefix}.txt \\
        ${reference} \\
        ${anno} \\
        --thread_num ${task.cpus} \\
        ${args}
    ${cleanup_cmd}
    """

    stub:
    def args = ciri2_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    touch ${prefix}.txt
    """
}
