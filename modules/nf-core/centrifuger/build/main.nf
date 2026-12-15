// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CENTRIFUGER_BUILD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        references: Set<Path>,
        taxonomy_nodes: Path,
        taxonomy_names: Path,
        conversion_table: Path?,
        centrifuger_build_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs references, 'genomes/*'

    output:
    record(
        id: id,
        db: file(prefix, type: 'dir'),
    )

    script:
    def args = centrifuger_build_args ?: ''
    prefix = output_prefix ?: id

    // check if conversion table is given.
    if (!conversion_table) {
        error("CENTRIFUGER_BUILD module always requires a --conversion-table")
    }

    """
     #Create reference file from staged input file(s)
     find -L genomes/ -type f > reference_list.txt

     mkdir -p ${prefix}

     centrifuger-build \\
         -l reference_list.txt \\
         --taxonomy-tree ${taxonomy_nodes} \\
         --name-table ${taxonomy_names} \\
         --conversion-table ${conversion_table} \\
         -t ${task.cpus} \\
         -o ${prefix}/${prefix} \\
         ${args}
     """

    stub:
    def args = centrifuger_build_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}
    mkdir -p ${prefix}/
    touch ${prefix}/${prefix}.1.cfr
    touch ${prefix}/${prefix}.2.cfr
    touch ${prefix}/${prefix}.3.cfr
    touch ${prefix}/${prefix}.4.cfr
    """
}
