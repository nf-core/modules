// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DRAGMAP_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        hashmap: Path,
        fasta: Path?,
        sort_bam: Boolean,
        dragmap_align_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sam: file("*.sam", optional: true),
        bam: file("*.bam", optional: true),
        cram: file("*.cram", optional: true),
        crai: file("*.crai", optional: true),
        csi: file("*.csi", optional: true),
        log: file("*.log"),
    )

    script:
    def args = dragmap_align_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def reads_command = single_end ? "-1 ${reads.join(' ')}" : "-1 ${reads[0]} -2 ${reads[1]}"
    def samtools_command = sort_bam ? 'sort' : 'view'
    def extension_pattern = /(--output-fmt|-O)+\s+(\S+)/
    def extension_matcher = (args2 =~ extension_pattern)
    def extension = extension_matcher.getCount() > 0 ? extension_matcher[0][2].toLowerCase() : "bam"
    def reference = fasta && extension == "cram" ? "--reference ${fasta}" : ""
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }

    """
    dragen-os \\
        -r ${hashmap} \\
        ${args} \\
        --num-threads ${task.cpus} \\
        ${reads_command} \\
        2>| >(tee ${prefix}.dragmap.log >&2) \\
        | samtools ${samtools_command} ${args2} --threads ${task.cpus} ${reference} -o ${prefix}.${extension} -
    """

    stub:
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def extension_pattern = /(--output-fmt|-O)+\s+(\S+)/
    def extension_matcher = (args2 =~ extension_pattern)
    def extension = extension_matcher.getCount() > 0 ? extension_matcher[0][2].toLowerCase() : "bam"
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }

    def create_index = ""
    if (extension == "cram") {
        create_index = "touch ${prefix}.crai"
    }
    else if (extension == "bam") {
        create_index = "touch ${prefix}.csi"
    }

    """
    touch ${prefix}.${extension}
    ${create_index}
    touch ${prefix}.log
    """
}
