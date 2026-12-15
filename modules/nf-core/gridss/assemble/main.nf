// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIDSS_ASSEMBLE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: Set<Path>,
        preprocess_dir: Set<Path>,
        fasta: Path,
        fasta_fai: Path,
        bwa_index: Path,
        gridss_config: Path?,
        gridss_assemble_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        assemble_dir: tuple(file("*.gridss.working", type: 'dir'), file("*.sv.assembly.bam")),
    )

    script:
    def args = gridss_assemble_args ?: ''
    def prefix = output_prefix ?: id
    def arg_config = gridss_config ? "-c ${gridss_config}" : ""
    def jvmheap = (task.memory.toBytes() * 95 + 50).intdiv(100)
    """
    # GRIDSS requires the BWA index files to share the reference fasta basename
    index_files=(\$(find -L "${bwa_index}" -regex '.*\\.\\(amb\\|ann\\|pac\\|gridsscache\\|sa\\|bwt\\|img\\|alt\\)\$'))
    for index_file in "\${index_files[@]}"; do
        ln -sf "\$index_file" "./${fasta}.\${index_file##*.}"
    done

    gridss ${args} \\
        --jvmheap ${jvmheap} \\
        --steps assemble \\
        --reference ${fasta} \\
        --workingdir "." \\
        --assembly ${prefix}.sv.assembly.bam \\
        --threads ${task.cpus} \\
        ${arg_config} \\
        ${bam.join(' ')}

    """

    stub:
    def prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}.sv.assembly.bam.gridss.working

    touch ${prefix}.sv.assembly.bam
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.cigar_metrics
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.coverage.blacklist.bed
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.downsampled_0.bed
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.excluded_0.bed
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.idsv_metrics
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.mapq_metrics
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.quality_distribution_metrics
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.subsetCalled_0.bed
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.sv.bam
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.sv.bam.bai
    touch ${prefix}.sv.assembly.bam.gridss.working/${prefix}.sv.assembly.bam.tag_metrics

    """
}
