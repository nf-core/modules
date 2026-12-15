// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PANAROO_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: List<Path>,
        panaroo_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${prefix}/*"),
        aln: file("${prefix}/core_gene_alignment.aln", optional: true),
    )

    script:
    prefix = output_prefix ?: id
    def args = panaroo_run_args ?: ''
    """
    panaroo \\
        ${args} \\
        -t ${task.cpus} \\
        -o ${prefix} \\
        -i ${gff.join(' ')}
    """

    stub:
    prefix = output_prefix ?: id
    def args = panaroo_run_args ?: ''
    def core_cmd = args.contains("-a core")

    """
    mkdir -p ${prefix}
    touch ${prefix}/combined_{DNA,protein}_CDS.fasta
    touch ${prefix}/combined_protein_cdhit_out.txt{,.clstr}
    touch ${prefix}/final_graph.gml
    touch ${prefix}/gene_data.csv
    touch ${prefix}/gene_presence_absence.{Rtab,csv}
    touch ${prefix}/gene_presence_absence_roary.csv
    touch ${prefix}/pan_genome_reference.fa
    touch ${prefix}/pre_filt_graph.gml
    touch ${prefix}/struct_presence_absence.Rtab
    touch ${prefix}/summary_statistics.txt

    if [ "${core_cmd}" == "true" ]; then
        touch ${prefix}/aligned_gene_sequences
        touch ${prefix}/alignment_entropy.csv
        touch ${prefix}/core_alignment{,_filtered}_header.embl
        touch ${prefix}/core_gene_alignment{,_filtered}.aln
    fi
    """
}
