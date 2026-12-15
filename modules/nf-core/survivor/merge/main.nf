// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SURVIVOR_MERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: Set<Path>,
        max_distance_breakpoints: Float,
        min_supporting_callers: Integer,
        account_for_type: Integer,
        account_for_sv_strands: Integer,
        estimate_distanced_by_sv_size: Integer,
        min_sv_size: Integer,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def prefix = output_prefix ?: id

    vcfs.each { vcf_file ->
        if (vcf_file.extension == "gz") {
            error("Gzipped files are not supported by Survivor, please gunzip your VCF files first.")
            // https://github.com/fritzsedlazeck/SURVIVOR/issues/158
        }
    }

    """
    SURVIVOR merge \\
        <(ls *.vcf) \\
        ${max_distance_breakpoints} \\
        ${min_supporting_callers} \\
        ${account_for_type} \\
        ${account_for_sv_strands} \\
        ${estimate_distanced_by_sv_size} \\
        ${min_sv_size} \\
        ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    vcfs.each { vcf_file ->
        if (vcf_file.extension == "gz") {
            error("Gzipped files are not supported by Survivor, please gunzip your VCF files first.")
            // https://github.com/fritzsedlazeck/SURVIVOR/issues/158
        }
    }
    """
    touch ${prefix}.vcf
    """
}
