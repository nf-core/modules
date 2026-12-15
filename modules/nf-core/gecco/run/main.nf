// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GECCO_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        hmm: Path?,
        model_dir: Path?,
        gecco_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genes: file("*.genes.tsv", optional: true),
        features: file("*.features.tsv"),
        clusters: file("*.clusters.tsv", optional: true),
        gbk: file("*_cluster_*.gbk", optional: true),
        json: file("*.json", optional: true),
    )

    script:
    def args = gecco_run_args ?: ''
    def prefix = output_prefix ?: id
    def custom_model = model_dir ? "--model ${model_dir}" : ""
    def custom_hmm = hmm ? "--hmm ${hmm}" : ""
    """
    gecco \\
        run \\
        ${args} \\
        -j ${task.cpus} \\
        -o ./ \\
        -g ${input} \\
        ${custom_model} \\
        ${custom_hmm}

    for i in \$(find -name '${input.baseName}*' -type f); do
        mv \$i \${i/${input.baseName}/${prefix}};
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.genes.tsv
    touch ${prefix}.features.tsv
    touch ${prefix}.clusters.tsv
    touch NC_018507.1_cluster_1.gbk
    """
}
