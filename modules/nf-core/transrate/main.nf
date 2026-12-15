// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRANSRATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: Path,
        reference: Path?,
        transrate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        assemblies: file("*.assemblies.csv"),
        contigs: file("*.contigs.csv"),
    )

    script:
    def args = transrate_args ?: ''
    def prefix = output_prefix ?: id
    def reference_arg = reference ? "--reference ${reference}" : ''
    """
    transrate \\
        ${args} \\
        --threads ${task.cpus} \\
        --assembly ${assembly} \\
        ${reference_arg} \\
        --output .

    mv assemblies.csv ${prefix}.assemblies.csv
    # transrate always writes contigs.csv into a subdirectory named after the assembly's
    # own basename (not configurable via --output).
    mv ${assembly.baseName}/contigs.csv ${prefix}.contigs.csv

    # transrate writes the resolved absolute path of the input assembly into the first
    # column of the report; that path is task-work-directory-specific, so replace it with
    # just the file's own name to keep the column meaningful without embedding a
    # non-portable, non-reproducible absolute path.
    sed -i "2s@^[^,]*@${assembly.name}@" ${prefix}.assemblies.csv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.assemblies.csv
    touch ${prefix}.contigs.csv
    """
}
