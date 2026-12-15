// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIDSS_PREPROCESS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fasta_fai: Path,
        bwa_index: Path,
        gridss_preprocess_args: String?
    )

    output:
    record(
        id: id,
        preprocess_dir: file("*.gridss.working", type: 'dir'),
    )

    script:
    def args = gridss_preprocess_args ?: ''

    """
    # GRIDSS requires all BWA index files to have the exact
    # same basename as the reference fasta. This is a hard
    # requirement of the tool - it will fail to find indices otherwise.
    index_files=(\$(find -L "${bwa_index}" -regex '.*\\.\\(amb\\|ann\\|pac\\|gridsscache\\|sa\\|bwt\\|img\\|alt\\)\$'))

    for index_file in "\${index_files[@]}"; do
        ln -sf "\$index_file" "./${fasta}.\${index_file##*.}"
    done

    gridss \\
        --threads ${task.cpus} \\
        --steps preprocess \\
        --jvmheap ${task.memory.toGiga() - 1}g \\
        --otherjvmheap ${task.memory.toGiga() - 1}g \\
        --reference ${fasta} \\
        ${args} \\
        ${bam}
    """

    stub:
    def bam_name = bam.baseName

    """
    mkdir -p ${bam_name}.gridss.working/
    cd ${bam_name}.gridss.working/

    touch ${bam_name}.gridss.targeted.bam.cigar_metrics
    touch ${bam_name}.gridss.targeted.bam.computesamtags.changes.tsv
    touch ${bam_name}.gridss.targeted.bam.coverage.blacklist.bed
    touch ${bam_name}.gridss.targeted.bam.idsv_metrics
    touch ${bam_name}.gridss.targeted.bam.insert_size_histogram.pdf
    touch ${bam_name}.gridss.targeted.bam.insert_size_metrics
    touch ${bam_name}.gridss.targeted.bam.mapq_metrics
    touch ${bam_name}.gridss.targeted.bam.sv.bam
    touch ${bam_name}.gridss.targeted.bam.sv.bam.csi
    touch ${bam_name}.gridss.targeted.bam.tag_metrics
    """
}
