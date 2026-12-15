// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGER_MKFASTQ {
    tag "${lane ? id + "." + lane : id}"
    label 'process_medium'

    container "quay.io/nf-core/cellrangermkfastq:9.0.1"

    input:
    record(
        id: String,
        lane: String?,
        csv: Path,
        bcl: Path,
        cellranger_mkfastq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*_outs/outs/fastq_path/**/**_S[0-9]*_R?_00?.fastq.gz"),
        fastq_idx: file("*_outs/outs/fastq_path/**/**_S[0-9]*_I?_00?.fastq.gz", optional: true),
        undetermined_fastq: files("*_outs/outs/fastq_path/Undetermined*.fastq.gz", optional: true),
        reports: file("*_outs/outs/fastq_path/Reports", type: 'dir', optional: true),
        stats: file("*_outs/outs/fastq_path/Stats", type: 'dir', optional: true),
        interop: file("*_outs/outs/interop_path/*.bin"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_MKFASTQ module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellranger_mkfastq_args ?: ''
    def prefix = output_prefix ?: id //run_dir (bcl) and id must be different because a folder is created with the id value
    """
    cellranger \\
        mkfastq \\
        --id=${prefix}_outs \\
        --run=${bcl} \\
        --csv=${csv} \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_MKFASTQ module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id
    """
    # data for reports output channel
    mkdir -p "${prefix}_outs/outs/fastq_path/Reports"
    # data for stats output channel
    mkdir -p "${prefix}_outs/outs/fastq_path/Stats"
    # data for interops output channel
    mkdir -p "${prefix}_outs/outs/interop_path/"
    touch "${prefix}_outs/outs/interop_path/IndexMetricsOut.bin"
    # data for fastq channels
    mkdir -p "${prefix}_outs/outs/fastq_path/sample/files/"
    touch "${prefix}_outs/outs/fastq_path/Undetermined_fake_file.fastq"
    touch "${prefix}_outs/outs/fastq_path/sample/files/fake_sample_S1_R1_001.fastq"
    touch "${prefix}_outs/outs/fastq_path/sample/files/fake_sample_S1_I1_001.fastq"
    gzip "${prefix}_outs/outs/fastq_path/Undetermined_fake_file.fastq"
    gzip "${prefix}_outs/outs/fastq_path/sample/files/fake_sample_S1_R1_001.fastq"
    gzip "${prefix}_outs/outs/fastq_path/sample/files/fake_sample_S1_I1_001.fastq"
    """
}
