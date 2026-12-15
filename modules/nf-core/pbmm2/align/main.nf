// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBMM2_ALIGN {
    tag id
    label 'process_high'


    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        pbmm2_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: files("*.bam"),
        index: files("*.{bai,csi}", optional: true),
    )

    script:
    def args = pbmm2_align_args ?: ''
    def prefix = output_prefix ?: id
    """
    fasta="${fasta}"
    if [[ \${fasta} == *.fna ]]; then
        new_name=\${fasta%.fna}.fa
        mv \${fasta} \${new_name}
        fasta=\${new_name}
    elif [[ \${fasta} == *.fna.gz ]]; then
        new_name=\${fasta%.fna.gz}.fa.gz
        mv \${fasta} \${new_name}
        fasta=\${new_name}
    fi

    pbmm2 \\
        align \\
        ${args} \\
        \${fasta} \\
        ${bam} \\
        ${prefix}.bam \\
        --num-threads ${task.cpus}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.bai
    """
}
