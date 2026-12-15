// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_COLLECTSTATS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samples_meta: List<Record>,
        trimlogs: Set<Path>?,
        bblogs: Set<Path>?,
        idxstats: Set<Path>,
        fcs: List<Path>,
        mergetab: Path?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/collectstats.R", checkIfExists: true), 'collectstats.R'

    output:
    record(
        id: id,
        overall_stats: file(outfile),
    )

    script:
    def prefix = output_prefix ?: id
    outfile = "${prefix}.overall_stats.tsv.gz"
    def fcs_args = fcs.collect { f -> "'${f.name}'" }.join(' ')
    def sample_args = samples_meta.collect { s -> "'${s.id}' '${s.single_end ? 'true' : 'false'}'" }.join(' ')
    """
    ./collectstats.R '${outfile}' '${trimlogs ? 'true' : ''}' '${mergetab?.name ?: ''}' '${fcs.size()}' ${fcs_args} ${sample_args}
    """

    stub:
    def prefix = output_prefix ?: id
    outfile = "${prefix}.overall_stats.tsv.gz"
    """
    cat /dev/null | gzip -c > ${outfile}
    """
}
