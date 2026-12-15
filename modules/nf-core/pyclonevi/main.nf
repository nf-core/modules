// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYCLONEVI {
    tag id
    label "process_high"
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        patient: String,
        rds_join: Path,
        tumour_samples: List<String>,
        pyclonevi_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/main_script.py", checkIfExists: true), 'main_script.py'

    output:
    record(
        id: id,
        ctree_input: file("*_cluster_table.csv"),
        pyclone_input: files("*.tsv"),
        pyclone_all_fits: file("*_all_fits.h5"),
        pyclone_best_fit: file("*_best_fit.txt"),
    )

    script:
    """
    ./main_script.py '${id}' '${patient}' '${rds_join.name}' '${tumour_samples}' '${output_prefix ?: ''}' '${pyclonevi_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_cluster_table.csv
    touch ${prefix}.tsv
    touch ${prefix}_all_fits.h5
    touch ${prefix}_best_fit.txt
    """
}
