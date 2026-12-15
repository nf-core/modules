// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LEAFCUTTER_CLUSTERREGTOOLS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        juncfiles: Set<Path>,
        leafcutter_clusterregtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pooled: file("*_pooled"),
        refined: file("*_refined"),
        sortedlibs: file("*_sortedlibs"),
        counts: files("*_perind*.counts.gz"),
        numers: file("*_perind_numers*.counts.gz"),
    )

    script:
    def args = leafcutter_clusterregtools_args ?: ''
    def prefix = output_prefix ?: id
    """
    printf '%s\\n' ${juncfiles.join(' ')} | sort > juncfiles_list.txt

    leafcutter-cluster \\
        -j juncfiles_list.txt \\
        -r ./ \\
        -o ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def const_suffix = leafcutter_clusterregtools_args?.contains("--includeconst") || leafcutter_clusterregtools_args?.contains("-C") ? ".const" : ""
    """
    touch ${prefix}_pooled
    touch ${prefix}_refined
    touch ${prefix}_sortedlibs
    echo "" | gzip > ${prefix}_perind${const_suffix}.counts.gz
    echo "" | gzip > ${prefix}_perind_numers${const_suffix}.counts.gz
    """
}
