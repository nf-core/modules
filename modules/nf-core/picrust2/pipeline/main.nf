// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICRUST2_PIPELINE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequences: Path,
        otu_table: Path,
        picrust2_pipeline_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output_dir: file("${prefix}/", type: 'dir'),
        trees: files("${prefix}/*_reduced.tre"),
        function_abundances: files("${prefix}_metagenome_*_abundances.tsv.gz"),
        pathway_abundances: file("${prefix}_pathway_abundances.tsv.gz"),
    )

    script:
    def args = picrust2_pipeline_args ?: ''
    prefix = output_prefix ?: id
    """
    picrust2_pipeline.py \\
        --study_fasta ${sequences} \\
        --input ${otu_table} \\
        --processes ${task.cpus} \\
        --output ${prefix} \\
        ${args}

    cp ${prefix}/pathways_out/path_abun_unstrat.tsv.gz ${prefix}_pathway_abundances.tsv.gz

    for metagenome_dir in ${prefix}/*_metagenome_out; do
        func_type=\$(basename \$metagenome_dir _metagenome_out)
        cp \${metagenome_dir}/pred_metagenome_unstrat.tsv.gz ${prefix}_metagenome_\${func_type}_abundances.tsv.gz
    done
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/bac_reduced.tre
    echo "" | gzip > ${prefix}_metagenome_EC_abundances.tsv.gz
    echo "" | gzip > ${prefix}_pathway_abundances.tsv.gz
    """
}
