// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_BATCH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumor: Path?,
        tumor_index: Path?,
        normal: List<Path>,
        normal_index: Set<Path>,
        fasta: Path?,
        fasta_fai: Path?,
        targets: Path?,
        reference: Path?,
        panel_of_normals: Boolean,
        cnvkit_batch_args: String?
    )

    output:
    record(
        id: id,
        bed: files("*.bed"),
        cnn: files("*.cnn", optional: true),
        cnr: file("*.cnr", optional: true),
        cns: files("*.cns", optional: true),
        pdf: file("*.pdf", optional: true),
        png: file("*.png", optional: true),
    )

    script:
    def args = cnvkit_batch_args ?: ''
    def tumor_exists = tumor != null
    def normal_exists = normal.size() > 0
    def reference_exists = reference != null
    // execute samtools only when cram files are input, cnvkit runs natively on cram but is prohibitively slow
    def tumor_cram = tumor_exists && tumor.extension == "cram"
    def normal_cram = normal_exists && normal.size() == 1 && normal[0].extension == "cram"

    def tumor_out = tumor_cram ? "${tumor.baseName}.bam" : "${tumor?.name ?: ''}"

    // tumor_only mode does not need fasta & target
    // instead a pre-computed reference.cnn may be supplied which is built from fasta & target
    def normal_out = ""
    def normal_args = ""
    def fasta_args = ""
    def fai_reference = fasta_fai != null ? "--fai-reference ${fasta_fai}" : ""

    if (normal_exists) {
        def normal_prefix = normal.size() == 1 ? normal[0].baseName : "${normal.collect { f -> f.baseName }}"
        normal_out = normal_cram ? "${normal_prefix}" + ".bam" : normal.join(' ')
        fasta_args = fasta != null ? "--fasta ${fasta}" : ""

        // germline mode
        // normal samples must be input without a flag
        // requires flag --normal to be empty []
        if (!tumor_exists) {
            tumor_out = "${normal_prefix}" + ".bam"
            normal_args = "--normal "
        }
        else {
            normal_args = normal_prefix ? "--normal ${normal_out}" : ""
        }
        if (reference_exists) {
            fasta_args = ""
            normal_args = ""
        }
    }
    // generation of panel of normals
    def generate_pon = panel_of_normals

    if (generate_pon && !tumor_exists) {
        def pon_input = normal.join(' ')
        normal_args = "--normal ${pon_input}"
        tumor_out = ""
    }

    // tumor_only mode and no reference
    // generate a "flat" reference which assumes equal coverage
    // by passing '--normal' without any files
    if (!reference_exists && !normal_exists && tumor_exists) {
        normal_args = normal_args ?: "--normal"
    }

    def target_args = targets != null && !reference_exists ? "--targets ${targets}" : ""
    def reference_args = reference != null ? "--reference ${reference}" : ""

    def samtools_cram_convert = ''
    samtools_cram_convert += normal_cram ? "    samtools view -T ${fasta} ${fai_reference} ${normal[0]} -@ ${task.cpus} -o ${normal_out}\n" : ''
    samtools_cram_convert += normal_cram ? "    samtools index ${normal_out}\n" : ''
    samtools_cram_convert += tumor_cram ? "    samtools view -T ${fasta} ${fai_reference} ${tumor} -@ ${task.cpus} -o ${tumor_out}\n" : ''
    samtools_cram_convert += tumor_cram ? "    samtools index ${tumor_out}\n" : ''
    """
    ${samtools_cram_convert}
    cnvkit.py \\
        batch \\
        ${tumor_out} \\
        ${normal_args} \\
        ${fasta_args} \\
        ${reference_args} \\
        ${target_args} \\
        --processes ${task.cpus} \\
        ${args}
    """

    stub:
    def tumor_exists = tumor != null
    def reference_exists = reference != null
    // identify BED naming pattern
    def bed_prefix = reference_exists ? reference.baseName : targets != null ? targets.baseName : ""
    def bed_suffix = reference_exists ? "-tmp.bed" : ".bed"
    // execute samtools only when cram files are input, cnvkit runs natively on cram but is prohibitively slow
    def out_base_name = tumor_exists ? tumor.baseName : normal.size() == 1 ? normal[0].baseName : "${normal.collect { f -> f.baseName }}"
    """
    touch ${bed_prefix}.antitarget${bed_suffix}
    touch ${bed_prefix}.target${bed_suffix}
    touch "reference.cnn"
    touch ${out_base_name}.antitargetcoverage.cnn
    touch ${out_base_name}.bintest.cns
    touch ${out_base_name}.call.cns
    touch ${out_base_name}.cnr
    touch ${out_base_name}.cns
    touch ${out_base_name}.targetcoverage.cnn
    """
}
