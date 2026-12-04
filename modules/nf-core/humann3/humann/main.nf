// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process HUMANN3_HUMANN {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d9/d9f334169a5be09c57b17a471483b0e098ac094d8b0526429b3769cd29426fb9/data'
        : 'community.wave.seqera.io/library/humann_metaphlan_python:6390da0cc7a11642'}"

    input:
    tuple val(meta), path(input), path(profile)
    tuple val(meta2), path(nucleotide_db)
    tuple val(meta3), path(protein_db)
    tuple val(meta4), path(pathways_db)
    tuple val(meta5), path(id_mapping)

    output:
    tuple val(meta), path("${prefix}_genefamilies.tsv.gz") , emit: genefamilies, optional: true
    tuple val(meta), path("${prefix}_pathabundance.tsv.gz"), emit: pathabundance
    tuple val(meta), path("${prefix}_pathcoverage.tsv.gz") , emit: pathcoverage, optional: true
    tuple val(meta), path("${prefix}_reactions.tsv.gz")    , emit: reactions, optional: true
    tuple val(meta), path("${prefix}_humann_temp")         , emit: temp, optional: true
    tuple val(meta), path("${prefix}.log")                 , emit: log
    tuple val("${task.process}"), val('HUMAnN'),    eval("humann --version 2>&1 | sed 's/humann v//'"),       emit: versions_humann,    topic: versions
    tuple val("${task.process}"), val('MetaPhlAn'), eval("metaphlan --version 2>&1 | sed 's/MetaPhlAn version //; s/ (.*//'"), emit: versions_metaphlan, topic: versions
    tuple val("${task.process}"), val('Python'),    eval("python --version 2>&1 | sed 's/Python //'"),               emit: versions_python,    topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    if ((args =~ /--output-format(\s+|=)["']?biom/).find()) {
        error "HUMANN3_HUMANN does not support '--output-format biom': the module only collects gzipped TSV tables. Remove it from ext.args."
    }
    def pathways_files = [pathways_db].flatten()
    if (pathways_files.size() > 2) {
        error "HUMANN3_HUMANN takes at most two pathways files, got ${pathways_files.size()}."
    }
    // with two files, HUMAnN reads the first as gene-to-reaction and the second as reaction-to-pathway mapping
    def pathways_option = pathways_files ? "--pathways-database \"${pathways_files.join(',')}\"" : ''
    def id_mapping_option = id_mapping ? "--id-mapping \"${id_mapping}\"" : ''
    """
    PROTS_DB=`find -L "${protein_db}" -name "*.dmnd" -exec dirname {} \\;`
    nuclist=`find -L "${nucleotide_db}" -name "*.ffn.gz" -print -quit `
    NUCS_DB=\$(dirname "\$nuclist")

    humann \\
        $args \\
        --threads ${task.cpus} \\
        --input "${input}" \\
        --protein-database "\${PROTS_DB}" \\
        --nucleotide-database "\${NUCS_DB}" \\
        --output-basename "${prefix}" \\
        --taxonomic-profile "${profile}" \\
        ${pathways_option} \\
        ${id_mapping_option} \\
        --o-log "${prefix}.log" \\
        --output .

    for table in genefamilies pathabundance pathcoverage; do
        if [ -f "${prefix}_\${table}.tsv" ]; then
            gzip -n "${prefix}_\${table}.tsv"
        fi
    done
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    if ((args =~ /--output-format(\s+|=)["']?biom/).find()) {
        error "HUMANN3_HUMANN does not support '--output-format biom': the module only collects gzipped TSV tables. Remove it from ext.args."
    }
    def pathways_files = [pathways_db].flatten()
    if (pathways_files.size() > 2) {
        error "HUMANN3_HUMANN takes at most two pathways files, got ${pathways_files.size()}."
    }
    def temp_stub = args.contains('--remove-temp-output') ? '' : "mkdir -p \"${prefix}_humann_temp\" && touch \"${prefix}_humann_temp/${prefix}_bowtie2_aligned.sam\""
    """
    echo "" | gzip > "${prefix}_genefamilies.tsv.gz"
    echo "" | gzip > "${prefix}_pathabundance.tsv.gz"
    echo "" | gzip > "${prefix}_pathcoverage.tsv.gz"
    touch "${prefix}.log"
    ${temp_stub}
    """
}
