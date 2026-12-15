nextflow.enable.types = true

process COLABFOLD_COLABFOLD {
    tag id
    label 'process_high'
    label 'process_gpu'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        fasta: Path,
        weights: Path,
        templates: Set<Path>?,
        pdb_hits: Path?,
        local_pdb: Path?,
        colabfold_colabfold_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs templates, 'templates/*'

    output:
    record(
        id: id,
        pdb: file("${prefix}/*_rank_*.pdb", optional: true),
        json: file("${prefix}/*_scores_rank_*.json", optional: true),
        pae: file("${prefix}/*_predicted_aligned_error_v1.json", optional: true),
        a3m: file("${prefix}/*.a3m", optional: true),
        png: files("${prefix}/*.png", optional: true),
        pickle: file("${prefix}/*.pickle", optional: true),
        npy: file("${prefix}/*_repr_*.npy", optional: true),
        zip: file("${prefix}/*.result.zip", optional: true),
        templates: file("${prefix}/*_template_domain_names.json", optional: true),
        config: file("${prefix}/config.json", optional: true),
        bibtex: file("${prefix}/cite.bibtex", optional: true),
        log: file("${prefix}/log.txt", optional: true),
    )

    script:
    def args = colabfold_colabfold_args ?: ''
    prefix = output_prefix ?: id
    // Templates are only used when ext.args also contains --templates
    def template = templates ? "--custom-template-path templates" : ''
    def hit_file = pdb_hits ? "--pdb-hit-file ${pdb_hits}" : ''
    def pdb_local = local_pdb ? "--local-pdb-path ${local_pdb}" : ''
    """
    # Under Docker the container runs as the host UID, which has no home
    # directory; colabfold_batch needs a writable HOME for its caches.
    export HOME="\$PWD"

    colabfold_batch \\
        ${fasta} \\
        ${prefix} \\
        --data ${weights} \\
        ${template} \\
        ${hit_file} \\
        ${pdb_local} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    // colabfold_batch names each query after its FASTA header, or after the file for an A3M
    def queries = fasta.name.endsWith('.a3m') ? "echo '${fasta.baseName}'" : "grep '^>' ${fasta} | sed 's/^>//'"
    """
    mkdir ${prefix}
    ${queries} | sed 's/[^A-Za-z0-9_.-]/_/g' | while read -r name; do
        touch ${prefix}/\${name}_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb
        touch ${prefix}/\${name}_scores_rank_001_alphafold2_ptm_model_1_seed_000.json
        touch ${prefix}/\${name}_predicted_aligned_error_v1.json
        touch ${prefix}/\${name}.a3m
        touch ${prefix}/\${name}_coverage.png
        touch ${prefix}/\${name}_pae.png
        touch ${prefix}/\${name}_plddt.png
    done
    if [ -s ${fasta} ]; then
        touch ${prefix}/config.json
        touch ${prefix}/cite.bibtex
        touch ${prefix}/log.txt
    fi
    """
}
