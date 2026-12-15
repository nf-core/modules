// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CATPACK_CONTIGS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contigs: List<Path>,
        database: Path,
        taxonomy: Path,
        proteins: Path?,
        diamond_table: Path?,
        catpack_contigs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        orf2lca: file("*.ORF2LCA.txt"),
        contig2classification: file("*.contig2classification.txt"),
        log: file("*.log"),
        diamond: file("*.diamond", optional: true),
        faa: file("*.predicted_proteins.faa", optional: true),
        gff: file("*.gff", optional: true),
    )

    script:
    def args = catpack_contigs_args ?: ''
    def prefix = output_prefix ?: id
    def premade_proteins = proteins != null ? "--proteins_fasta ${proteins}" : ''
    def premade_table = diamond_table != null ? "--diamond_alignment ${diamond_table}" : ''
    """
    # CAT_pack does not support gzipped input, so decompress any gzipped contigs.
    contigs_fastas=""
    for f in ${contigs.join(' ')}; do
        if [[ "\$f" == *.gz ]]; then
            gunzip -c "\$f" > "\$(basename "\$f" .gz)"
            contigs_fastas="\${contigs_fastas} \$(basename "\$f" .gz)"
        else
            contigs_fastas="\${contigs_fastas} \$f"
        fi
    done

    CAT_pack contigs \\
        --nproc ${task.cpus} \\
        --contigs_fasta \${contigs_fastas## } \\
        --database_folder ${database} \\
        --taxonomy_folder ${taxonomy} \\
        --out_prefix ${prefix} \\
        ${premade_proteins} \\
        ${premade_table} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.ORF2LCA.txt
    touch ${prefix}.contig2classification.txt
    touch ${prefix}.log
    touch ${prefix}.diamond
    touch ${prefix}.predicted_proteins.faa
    touch ${prefix}.predicted_proteins.gff
    """
}
