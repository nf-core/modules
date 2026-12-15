// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SIGPROFILER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tsv_list: List<Path>,
        genome_installed_path: Path?,
        seeds: Path?,
        genome: String,
        sigprofiler_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs tsv_list, '*.tsv'
    stageAs file("${moduleDir}/scripts/main_script.py", checkIfExists: true), 'main_script.py'

    output:
    record(
        id: id,
        results_sigprofiler: files("results/*"),
    )

    script:
    def prefix = output_prefix ?: id
    // Upstream read the args inside a Python string literal, so quoted values such as context_type:'96,DINUC,ID' stay intact; escape ' for the shell
    def args_quoted = (sigprofiler_args ?: '').replace("'", "'\\''")
    """
    ./main_script.py '${prefix}' '${genome}' '${seeds?.name ?: ''}' '${genome_installed_path?.name ?: ''}' '${args_quoted}' '${tsv_list.join(' ')}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p results/input
    touch results/input/input_data.txt

    # Create per-context outputs
    for sig in SBS96 DBS78 ID83; do

        mkdir -p results/\$sig/\$sig/Suggested_Solution/COSMIC_\${sig}_Decomposed_Solution/Signatures/
        touch    results/\$sig/\$sig/Samples.txt
        touch    results/\$sig/\$sig/Suggested_Solution/COSMIC_\${sig}_Decomposed_Solution/Signatures/COSMIC_\${sig}_Signatures.txt

        type=\$(echo "\$sig" | sed 's/[0-9]*//')   # e.g. SBS96 → SBS, ID83 → ID, DBS78 → DBS
        mkdir -p results/output/\$type
        touch    results/output/\$type/${prefix}.\${sig}.all
    done
    """
}
