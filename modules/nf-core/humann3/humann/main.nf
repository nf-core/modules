// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HUMANN3_HUMANN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        profile: Path,
        nucleotide_db: Path,
        protein_db: Path,
        pathways_db: List<Path>,
        id_mapping: Path?,
        humann3_humann_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genefamilies: file("${prefix}_genefamilies.tsv.gz", optional: true),
        pathabundance: file("${prefix}_pathabundance.tsv.gz"),
        pathcoverage: file("${prefix}_pathcoverage.tsv.gz", optional: true),
        reactions: file("${prefix}_reactions.tsv.gz", optional: true),
        temp: file("${prefix}_humann_temp", type: 'dir', optional: true),
        log: file("${prefix}.log"),
    )

    script:
    def args = humann3_humann_args ?: ''
    prefix = output_prefix ?: id
    if (args ==~ /(?s).*--output-format(\s+|=)["']?biom.*/) {
        error("HUMANN3_HUMANN does not support '--output-format biom': the module only collects gzipped TSV tables. Remove it from ext.args.")
    }
    def pathways_files = pathways_db
    if (pathways_files.size() > 2) {
        error("HUMANN3_HUMANN takes at most two pathways files, got ${pathways_files.size()}.")
    }
    // with two files, HUMAnN reads the first as gene-to-reaction and the second as reaction-to-pathway mapping
    def pathways_option = pathways_files ? "--pathways-database \"${pathways_files.join(',')}\"" : ''
    def id_mapping_option = id_mapping ? "--id-mapping \"${id_mapping}\"" : ''
    """
    PROTS_DB=`find -L "${protein_db}" -name "*.dmnd" -exec dirname {} \\;`
    nuclist=`find -L "${nucleotide_db}" -name "*.ffn.gz" -print -quit `
    NUCS_DB=\$(dirname "\$nuclist")

    humann \\
        ${args} \\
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
    def args = humann3_humann_args ?: ''
    prefix = output_prefix ?: id
    if (args ==~ /(?s).*--output-format(\s+|=)["']?biom.*/) {
        error("HUMANN3_HUMANN does not support '--output-format biom': the module only collects gzipped TSV tables. Remove it from ext.args.")
    }
    def pathways_files = pathways_db
    if (pathways_files.size() > 2) {
        error("HUMANN3_HUMANN takes at most two pathways files, got ${pathways_files.size()}.")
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
