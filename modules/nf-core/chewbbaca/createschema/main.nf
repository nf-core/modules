// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHEWBBACA_CREATESCHEMA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Set<Path>,
        prodigal_tf: Path?,
        cds: Path?,
        chewbbaca_createschema_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, 'input_genomes/*'

    output:
    record(
        id: id,
        schema: file("results/${id}", type: 'dir'),
        cds_coordinates: file("results/cds_coordinates.tsv"),
        invalid_cds: file("results/invalid_cds.txt"),
    )

    script:
    def args = chewbbaca_createschema_args ?: ''
    def prefix = output_prefix ?: id
    def schema = "--n ${prefix}"
    def prodigal_tf_opt = prodigal_tf ? "--ptf ${prodigal_tf}" : ""
    def cds_opt = cds ? "--cds ${cds}" : ""

    """
    find ./input_genomes/ -name "*.gz" | sed 's/.gz//' | xargs -I {} bash -c 'gzip -cdf {}.gz > {}'

    chewie \\
        CreateSchema \\
        -i input_genomes/ \\
        -o results \\
        ${schema} \\
        ${args} \\
        ${prodigal_tf_opt} \\
        ${cds_opt} \\
        --cpu ${task.cpus}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    mkdir -p results/${prefix}/short/
    touch results/${prefix}/contigs-protein{1..5}.fasta
    touch results/${prefix}/.genes_list
    touch results/${prefix}/.schema_config
    touch results/${prefix}/short/contigs-protein{1..5}_short.fasta
    touch results/cds_coordinates.tsv
    touch results/invalid_cds.txt
    """
}
