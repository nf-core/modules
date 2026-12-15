// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARACLU {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        min_cluster: Integer,
        paraclu_args: String?,
        paraclu_cut_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = paraclu_args ?: ''
    def args2 = paraclu_cut_args ?: ''
    def prefix = output_prefix ?: id
    """
    awk -F "\t" '{print\$1"\t"\$6"\t"\$2"\t"\$5}' < ${bed} > ${bed}_4P
    sort -k1,1 -k3n ${bed}_4P > ${bed}_4Ps
    paraclu ${args} ${min_cluster} ${bed}_4Ps > ${prefix}.clustered
    paraclu-cut ${args2} ${prefix}.clustered >  ${prefix}.clustered.simplified
    awk -F '\t' '{print \$1"\t"\$3"\t"\$4"\t"\$1":"\$3".."\$4","\$2"\t"\$6"\t"\$2}' ${prefix}.clustered.simplified >  ${prefix}.clustered.simplified.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.clustered.simplified.bed
    """
}
