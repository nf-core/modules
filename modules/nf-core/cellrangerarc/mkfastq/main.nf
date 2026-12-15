// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGERARC_MKFASTQ {
    tag id
    label 'process_medium'

    // WARNING !! Cell Ranger ARC mkfastq results are not deterministic, so the number of threads used in the process might affect the results.

    container "quay.io/nf-core/cellranger-arc-mkfastq:2.0.2"

    input:
    record(
        id: String,
        bcl: Path,
        csv: Path,
        cellrangerarc_mkfastq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("${prefix}/outs/fastq_path/*.fastq.gz"),
    )

    script:

    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERARC_MKFASTQ module does not support Conda. Please use docker or singularity containers.")
    }

    def args = cellrangerarc_mkfastq_args ?: ''
    prefix = output_prefix ?: "${id}_mkfastq"
    """
    cellranger-arc mkfastq --id=${prefix} \\
        --localmem=${task.memory.toGiga()} \\
        --localcores=${task.cpus} \\
        --run=${bcl} \\
        --csv=${csv} \\
        ${args}
    """

    stub:
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERARC_MKFASTQ module does not support Conda. Please use docker or singularity containers.")
    }

    prefix = output_prefix ?: id

    """
    mkdir -p "${prefix}/outs/fastq_path/"
    echo "" | gzip > ${prefix}/outs/fastq_path/Undetermined_S0_L001_I1_001.fastq.gz
    echo "" | gzip > ${prefix}/outs/fastq_path/Undetermined_S0_L001_R1_001.fastq.gz
    echo "" | gzip > ${prefix}/outs/fastq_path/Undetermined_S0_L001_R2_001.fastq.gz
    echo "" | gzip > ${prefix}/outs/fastq_path/Undetermined_S0_L001_R3_001.fastq.gz
    """
}
