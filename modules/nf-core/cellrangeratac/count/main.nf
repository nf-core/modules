// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGERATAC_COUNT {
    tag id
    label 'process_high'

    container "quay.io/nf-core/cellranger-atac:2.1.0"

    input:
    record(
        id: String,
        reads: List<Path>,
        reference: Path,
        cellrangeratac_count_args: String?
    )

    output:
    record(
        id: id,
        outs: files("${id}/outs/*"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERATAC_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellrangeratac_count_args ?: ''
    // cellranger-atac only accepts FASTQs named {sample}_S{n}[_L{lane}]_{R,I}{n}_001.fastq.gz
    def sample_arg = reads.collect { fastq -> fastq.name.replaceFirst(/_S\d+(_L\d{3})?_[RI]\d_\d{3}\.f(ast)?q\.gz$/, '') }.toSet().toList().join(",")
    def reference_name = reference.name
    """
    cellranger-atac \\
        count \\
        --id='${id}' \\
        --fastqs=. \\
        --reference=${reference_name} \\
        --sample=${sample_arg} \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}
    """

    stub:
    """
    mkdir -p "${id}/outs/"
    touch ${id}/outs/{filtered_peak_bc_matrix.h5,filtered_tf_bc_matrix.h5,raw_peak_bc_matrix.h5,summary.csv,summary.json,peak_motif_mapping.bed,peak_annotation.tsv,cut_sites.bigwig,singlecell.csv}

    mkdir -p "${id}/outs/filtered_peak_bc_matrix/"
    touch ${id}/outs/filtered_peak_bc_matrix/{barcodes.tsv,peaks.bed,matrix.mtx}

    mkdir -p "${id}/outs/filtered_tf_bc_matrix/"
    touch ${id}/outs/filtered_tf_bc_matrix/motifs.tsv
    echo | gzip > "${id}/outs/filtered_tf_bc_matrix/barcodes.tsv.gz"
    echo | gzip > "${id}/outs/filtered_tf_bc_matrix/matrix.mtx.gz"

    mkdir -p "${id}/outs/raw_peak_bc_matrix/"
    touch ${id}/outs/raw_peak_bc_matrix/{barcodes.tsv,peaks.bed,matrix.mtx}
    """
}
