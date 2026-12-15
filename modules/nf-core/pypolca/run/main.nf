// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYPOLCA_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contigs: Path,
        reads: List<Path>,
        pypolca_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        polished: file("${prefix}/*_corrected.fasta"),
        vcf: file("${prefix}/*.vcf"),
        report: file("${prefix}/*.report"),
    )

    script:
    def args = pypolca_run_args ?: '--careful'
    prefix = output_prefix ?: id
    def read_files = reads
    def read_file_arg = read_files.size() > 1 ? "-1 ${read_files[0]} -2 ${read_files[1]}" : "-1 ${read_files[0]}"
    """

    if [[ "${contigs}" == *.gz ]]; then
        gzip -cdf ${contigs} > contigs_uncompressed
    else
        cp ${contigs} contigs_uncompressed
    fi

    pypolca \
        run \
        -a contigs_uncompressed \\
        ${read_file_arg} \\
        -t ${task.cpus} \\
        -o ${prefix} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    def args = pypolca_run_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir ${prefix}
    touch ${prefix}/${prefix}_corrected.fasta
    touch ${prefix}/${prefix}.vcf
    touch ${prefix}/${prefix}.report
    """
}
