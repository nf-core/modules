// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RMATS_PREP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genome_bam: Path,
        reference_gtf: Path,
        read_length: Integer,
        rmats_prep_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rmats: file("*.rmats"),
        read_outcomes: file("*read_outcomes_by_bam.txt"),
    )

    script:
    def args = rmats_prep_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${genome_bam} > ${prefix}.prep.b1.txt

    rmats.py \\
        --task prep \\
        ${args} \\
        --nthread ${task.cpus} \\
        --b1 ${prefix}.prep.b1.txt \\
        --gtf ${reference_gtf} \\
        --readLength ${read_length} \\
        --tmp ${prefix}_rmats_tmp \\
        --od ${prefix}_rmats_prep

    cp ${prefix}_rmats_tmp/*.txt ${prefix}_read_outcomes_by_bam.txt
    cp ${prefix}_rmats_tmp/*.rmats ${prefix}.rmats
    """

    stub:
    def args = rmats_prep_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.rmats
    touch ${prefix}_read_outcomes_by_bam.txt
    """
}
