// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIDSS_CALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: Set<Path>,
        preprocess_dir: Set<Path>,
        assemble_dir: Path,
        assemble_bam: Path,
        fasta: Path,
        fasta_fai: Path,
        bwa_index: Path,
        gridss_config: Path?,
        gridss_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.sv.gridss.vcf.gz"),
    )

    script:
    def args = gridss_call_args ?: ''
    def prefix = output_prefix ?: id
    def arg_config = gridss_config ? "-c ${gridss_config}" : ""
    def jvmheap = Math.round(task.memory.toBytes() * 0.95)
    """
    # GRIDSS requires the BWA index files to share the reference fasta basename
    index_files=(\$(find -L "${bwa_index}" -regex '.*\\.\\(amb\\|ann\\|pac\\|gridsscache\\|sa\\|bwt\\|img\\|alt\\)\$'))
    for index_file in "\${index_files[@]}"; do
        ln -sf "\$index_file" "./${fasta}.\${index_file##*.}"
    done

    gridss ${args} \\
        --jvmheap ${jvmheap} \\
        --steps call \\
        --reference ${fasta} \\
        --workingdir  "." \\
        --assembly ${assemble_bam} \\
        --output ${prefix}.sv.gridss.vcf.gz \\
        --threads ${task.cpus} ${arg_config} ${bam.join(' ')}

    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.sv.gridss.vcf.gz
    """
}
