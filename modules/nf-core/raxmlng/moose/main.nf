// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAXMLNG_MOOSE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        data_type: String,
        raxmlng_moose_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        best_model: file("*.raxml.moose.bestModel"),
        log: file("*.raxml.log"),
    )

    script:
    def args = raxmlng_moose_args ?: ''
    def prefix = output_prefix ?: id
    // fix random seed for reproducibility if not specified in command line
    def seed = args ==~ /.*--seed.*/ ? '' : '--seed=42'
    """
    raxml-ng \\
        --moose \\
        ${args} ${seed} \\
        --msa ${alignment} \\
        --data-type ${data_type} \\
        --threads ${task.cpus} \\
        --prefix ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "GTR+FO+G4, noname = 1-1" > ${prefix}.raxml.moose.bestModel
    touch ${prefix}.raxml.log
    """
}
