// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ABRICATE_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: Path,
        databasedir: Path?,
        abricate_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.txt"),
    )

    script:
    def args = abricate_run_args ?: ''
    def prefix = output_prefix ?: id
    def datadir = databasedir ? "--datadir ${databasedir}" : ''
    """
    ## Symlink when necessary to rename the file to allow specifying the prefix variable inside report
    ## As the variable is what is used as the sample ID in the report file
    if [[ "${assembly}" != "${prefix}.fasta" ]]; then
        ln -s ${assembly} ${prefix}.fasta
    fi

    abricate \\
        ${prefix}.fasta \\
        ${args} \\
        ${datadir} \\
        --threads ${task.cpus} \\
        > ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
