// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JVARKIT_DICT2BED {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        dict_files: List<Path>,
        jvarkit_dict2bed_args: String?,
        jvarkit_dict2bed_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = jvarkit_dict2bed_args ?: ''
    def args2 = jvarkit_dict2bed_args2 ?: '' /* give a chance to run a command like '| cut -f1,2,3 |sort | uniq' */
    def prefix = output_prefix ?: id
    """
    mkdir TMP

    jvarkit -Xmx${task.memory.toGiga()}g -XX:-UsePerfData -Djava.io.tmpdir=TMP \\
        dict2bed \\
        ${args} ${dict_files.join(' ')} \\
        ${args2} > ${prefix}.bed

    rm -rf TMP
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.bed"
    """
}
