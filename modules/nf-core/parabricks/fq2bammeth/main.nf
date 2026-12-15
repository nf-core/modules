// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_FQ2BAMMETH {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        fasta: Path,
        index: Path,
        known_sites: List<Path>?,
        parabricks_fq2bammeth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        bai: file("*.bai"),
        qc_metrics: file("qc_metrics", optional: true),
        bqsr_table: file("*.table", optional: true),
        duplicate_metrics: file("duplicate-metrics.txt", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = parabricks_fq2bammeth_args ?: ''
    def prefix = output_prefix ?: id
    def has_known_sites = known_sites != null && !known_sites.isEmpty()
    def in_fq_command = single_end ? "--in-se-fq ${reads.join(' ')}" : "--in-fq ${reads.join(' ')}"
    def known_sites_command = has_known_sites ? known_sites.collect { knownSite -> "--knownSites ${knownSite}" }.join(' ') : ""
    def known_sites_output = has_known_sites ? "--out-recal-file ${prefix}.table" : ""
    def num_gpus = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ''
    """
    # Parabricks needs the fasta next to the index files, so build a local reference dir of symlinks
    mkdir -p ref
    for f in \$(readlink -f ${index})/*; do ln -sf \$f ref/; done
    ln -sf \$(readlink -f ${fasta}) ref/${fasta}

    pbrun \\
        fq2bam_meth \\
        --ref ref/${fasta} \\
        ${in_fq_command} \\
        --out-bam ${prefix}.bam \\
        ${known_sites_command} \\
        ${known_sites_output} \\
        ${num_gpus} \\
        --preserve-file-symlinks \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.bam.bai
    """
}
