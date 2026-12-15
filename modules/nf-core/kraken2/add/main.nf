// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKEN2_ADD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: List<Path>,
        taxonomy_names: Path,
        taxonomy_nodes: Path,
        accession2taxid: Set<Path>,
        seqid2taxid: Path?,
        kraken2_add_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs taxonomy_names, 'taxonomy/names.dmp'
    stageAs taxonomy_nodes, 'taxonomy/nodes.dmp'
    stageAs accession2taxid, 'taxonomy/*'
    stageAs seqid2taxid, 'seqid2taxid.map'

    output:
    record(
        id: id,
        library_added_files: files("${prefix}/library/added/*", includeInputs: true),
        seqid2taxid_map: file("${prefix}/seqid2taxid.map", includeInputs: true, optional: true),
        taxonomy_files: files("${prefix}/taxonomy/*", includeInputs: true),
    )

    script:
    def args = kraken2_add_args ?: ''
    prefix = output_prefix ?: id
    def fasta_names = fasta.collect { fasta_file -> "\"${fasta_file.name}\"" }.join(' ')
    def inject_custom_seqid2taxid_map = seqid2taxid ? "cp \"${seqid2taxid.name}\" \"${prefix}/\"" : ""
    """
    mkdir -p "${prefix}"
    mv "taxonomy" "${prefix}"

    ${inject_custom_seqid2taxid_map}

    for fasta_file in ${fasta_names}; do
        kraken2-build \\
            --add-to-library "\$fasta_file" \\
            --db "${prefix}" \\
            --threads ${task.cpus} \\
            ${args}
    done
    """

    stub:
    def args = kraken2_add_args ?: ''
    prefix = output_prefix ?: id
    def n_fasta = fasta.size()
    def touch_masked = args.contains('--no-masking') ? "" : "touch \"${prefix}\"/library/added/stub{1..${n_fasta}}.fna.masked"
    def inject_custom_seqid2taxid_map = seqid2taxid ? "cp \"${seqid2taxid.name}\" \"${prefix}/\"" : ""
    """
    echo "${args}"
    mkdir -p "${prefix}/library/added"
    mv "taxonomy" "${prefix}"

    ${inject_custom_seqid2taxid_map}

    touch "${prefix}"/library/added/prelim_map_stub{1..${n_fasta}}.txt "${prefix}"/library/added/stub{1..${n_fasta}}.fna
    ${touch_masked}
    """
}
