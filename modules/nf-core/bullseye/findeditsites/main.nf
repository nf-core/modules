nextflow.enable.types = true

process BULLSEYE_FINDEDITSITES {
    tag "${id} vs ${control_id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        control_id: String,
        edited_matrix: Path,
        edited_tbi: Path,
        control_matrix: Path,
        control_tbi: Path,
        annotation: Path,
        edit_type: String,
        min_edit: String,
        max_edit: String,
        edit_fold_threshold: String,
        min_edit_sites: String,
        edited_min_coverage: String,
        control_min_coverage: String,
        bullseye_findeditsites_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = bullseye_findeditsites_args ?: ''
    prefix = output_prefix ?: "${id}.vs.${control_id}"
    """
    perl -S Find_edit_sites.pl \\
        --annotationFile ${annotation} \\
        --EditedMatrix ${edited_matrix} \\
        --controlMatrix ${control_matrix} \\
        --editType ${edit_type} \\
        --minEdit ${min_edit} \\
        --maxEdit ${max_edit} \\
        --editFoldThreshold ${edit_fold_threshold} \\
        --MinEditSites ${min_edit_sites} \\
        --EditedMinCoverage ${edited_min_coverage} \\
        --ControlMinCoverage ${control_min_coverage} \\
        --outfile ${prefix}.bed \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.vs.${control_id}"
    """
    touch ${prefix}.bed
    """
}
