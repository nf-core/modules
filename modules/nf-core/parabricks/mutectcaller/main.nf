// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_MUTECTCALLER {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        tumor_bam: Path,
        tumor_bam_index: Path?,
        normal_bam: Path?,
        normal_bam_index: Path?,
        intervals: List<Path>?,
        fasta: Path,
        fasta_fai: Path?,
        panel_of_normals: Path?,
        panel_of_normals_index: Path?,
        germline_resource: Path?,
        germline_resource_index: Path?,
        alleles: Path?,
        alleles_index: Path?,
        parabricks_mutectcaller_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        tbi: file("${prefix}.vcf.gz.tbi"),
        stats: file("${prefix}.vcf.gz.stats"),
        f1r2: file("${prefix}.f1r2.tar.gz", optional: true),
        compatible_versions: file("compatible_versions.yml", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    def args = parabricks_mutectcaller_args ?: ''
    prefix = output_prefix ?: id

    def intervals_command = intervals ? intervals.collect { interval -> "--interval-file ${interval}" }.join(' ') : ""
    // prepon and postpon expect the index at <pon>.tbi
    def pon_index_command = panel_of_normals && panel_of_normals_index.name != "${panel_of_normals.name}.tbi" ? "cp -L ${panel_of_normals_index} ${panel_of_normals}.tbi" : ""
    def prepon_command = panel_of_normals ? "pbrun prepon --in-pon-file ${panel_of_normals} --preserve-file-symlinks" : ""
    def pon_command = panel_of_normals ? "--pon ${panel_of_normals}" : ""
    // pbrun postpon requires uncompressed .vcf input; output uncompressed when PON is provided
    def mutect_out = panel_of_normals ? "${prefix}.vcf" : "${prefix}.vcf.gz"
    def stats_rename = panel_of_normals ? "mv ${prefix}.vcf.stats ${prefix}.vcf.gz.stats" : ""
    def postpon_command = panel_of_normals ? "pbrun postpon --in-vcf ${prefix}.vcf --in-pon-file ${panel_of_normals} --out-vcf ${prefix}.vcf.gz --preserve-file-symlinks" : ""

    // mutectcaller expects the germline resource index at <germline_resource>.tbi
    def germline_index_command = germline_resource && germline_resource_index.name != "${germline_resource.name}.tbi" ? "cp -L ${germline_resource_index} ${germline_resource}.tbi" : ""
    def germline_command = germline_resource ? "--mutect-germline-resource ${germline_resource}" : ""

    // mutectcaller only finds the alleles index at <alleles>.tbi and reads the VCF without it otherwise
    def alleles_index_command = alleles && alleles_index.name != "${alleles.name}.tbi" ? "cp -L ${alleles_index} ${alleles}.tbi" : ""
    def alleles_command = alleles ? "--mutect-alleles ${alleles}" : ""

    def num_gpus = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ""
    def normal_bam_flag = normal_bam ? "--in-normal-bam ${normal_bam}" : ""
    """
    # if panel of normals specified, place its index at <pon>.tbi and run prepon
    ${pon_index_command}
    ${prepon_command}

    ${germline_index_command}
    ${alleles_index_command}

    pbrun \\
        mutectcaller \\
        --ref ${fasta} \\
        --in-tumor-bam ${tumor_bam} \\
        ${normal_bam_flag} \\
        ${pon_command} \\
        ${germline_command} \\
        ${alleles_command} \\
        --out-vcf ${mutect_out} \\
        ${intervals_command} \\
        ${num_gpus} \\
        --preserve-file-symlinks \\
        ${args}

    # if panel of normals specified, rename stats and run postpon
    ${stats_rename}
    ${postpon_command}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.vcf.gz.stats
    echo "" | gzip > ${prefix}.f1r2.tar.gz

    # Capture the full version output once and store it in a variable
    pbrun_version_output=\$(pbrun mutectcaller --version 2>&1)

    # Generate compatible_versions.yml
    cat <<EOF > compatible_versions.yml
    "${task.process}":
        pbrun_version: \$(echo "\$pbrun_version_output" | grep "pbrun:" | awk '{print \$2}')
        compatible_with:
        \$(echo "\$pbrun_version_output" | awk '/Compatible With:/,/^---/{ if (\$1 ~ /^[A-Z]/ && \$1 != "Compatible" && \$1 != "---") { printf "  %s: %s\\n", \$1, \$2 } }')
    EOF
    """
}
