// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOBSUITE_TYPER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path?,
        plasmid_mash_db: Path?,
        plasmid_meta_txt: Path?,
        plasmid_replicons_fas: Path?,
        repetitive_mask_fas: Path?,
        plasmid_mob_faa: Path?,
        plasmid_mpf_faa: Path?,
        plasmid_orit_fas: Path?,
        generate_biomarker_report: Boolean,
        generate_mge_report: Boolean,
        mobsuite_typer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: files("*.txt"),
        biomarker_report: file("*_biomarker_report.txt", optional: true),
        mge_report: file("*_mge_report.txt", optional: true),
    )

    script:
    def args = mobsuite_typer_args ?: ''
    def prefix = output_prefix ?: id
    def biomarker_report_cmd = generate_biomarker_report ? "--biomarker_report_file ${prefix}_biomarker_report.txt" : ''
    def mge_report_cmd = generate_mge_report ? "--mge_report_file ${prefix}_mge_report.txt" : ''
    def plasmid_mash_db_cmd = plasmid_mash_db ? "--plasmid_mash_db ${plasmid_mash_db}" : ''
    def plasmid_meta_cmd = plasmid_meta_txt ? "--plasmid_meta ${plasmid_meta_txt}" : ''
    def plasmid_replicons_cmd = plasmid_replicons_fas ? "--plasmid_replicons ${plasmid_replicons_fas}" : ''
    def repetitive_mask_cmd = repetitive_mask_fas ? "--repetitive_mask ${repetitive_mask_fas}" : ''
    def plasmid_mob_cmd = plasmid_mob_faa ? "--plasmid_mob ${plasmid_mob_faa}" : ''
    def plasmid_mpf_cmd = plasmid_mpf_faa ? "--plasmid_mpf ${plasmid_mpf_faa}" : ''
    def plasmid_orit_fas_cmd = plasmid_orit_fas ? "--plasmid_orit ${plasmid_orit_fas}" : ''
    def db_cmd = db ? "--database_directory ${db}" : ''
    """
    mob_typer \\
        --num_threads ${task.cpus} \\
        --sample_id ${prefix} \\
        ${args} \\
        --infile ${fasta} \\
        ${plasmid_mash_db_cmd} \\
        ${plasmid_meta_cmd} \\
        ${plasmid_replicons_cmd} \\
        ${repetitive_mask_cmd} \\
        ${plasmid_mob_cmd} \\
        ${plasmid_mpf_cmd} \\
        ${plasmid_orit_fas_cmd} \\
        ${db_cmd} \\
        --out_file ${prefix}.txt \\
        ${biomarker_report_cmd} \\
        ${mge_report_cmd}

    """

    stub:
    def args = mobsuite_typer_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.txt
    touch ${prefix}_biomarker_report.txt
    touch ${prefix}_mge_report.txt
    """
}
