// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMEM3_MEM {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        index: Path,
        fasta: Path?,
        sort_bam: Boolean,
        index_format: String?,
        bwamem3_mem_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aligned: file("*.{sam,bam,cram}"),
        index: file("*.{bai,csi,crai}", optional: true),
    )

    script:
    def args = bwamem3_mem_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def samtools_command = sort_bam ? 'sort' : 'view'

    def extension_pattern = /(--output-fmt|-O)+\s+(\S+)/
    def extension_matcher = (args2 =~ extension_pattern)
    def extension = extension_matcher.getCount() > 0 ? extension_matcher[0][2].toLowerCase() : "bam"
    def reference = fasta && extension == "cram" ? "--reference ${fasta}" : ""
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }
    // samtools picks the index format from the index file name given after `##idx##`
    def output_file = "${prefix}.${extension}"
    def write_index = ""
    if (index_format) {
        if (!sort_bam) {
            error("index_format requires sort_bam = true: only coordinate-sorted output can be indexed")
        }
        if (!(extension == "bam" && index_format in ['bai', 'csi']) && !(extension == "cram" && index_format == 'crai')) {
            error("index_format '${index_format}' is not valid for ${extension} output: use bai or csi for BAM, crai for CRAM")
        }
        output_file = "${prefix}.${extension}##idx##${prefix}.${extension}.${index_format}"
        write_index = args2.contains('--write-index') ? "" : "--write-index"
    }
    """
    # Skip the `index --meth` seed index: `mem --meth` derives it from the plain prefix.
    INDEX=`find -L ./ -name "*.amb" ! -name "*.meth.amb" | sed 's/\\.amb\$//'`

    bwa-mem3 \\
        mem \\
        ${args} \\
        -t ${task.cpus} \\
        \$INDEX \\
        ${reads.join(' ')} \\
        | samtools ${samtools_command} ${args2} ${write_index} -@ ${task.cpus} ${reference} -o '${output_file}' -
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
    if (index_format) {
        create_index = "touch ${prefix}.${extension}.${index_format}"
    }
    else if (args2.contains('--write-index') && extension in ['bam', 'cram']) {
        create_index = "touch ${prefix}.${extension}.${extension == 'cram' ? 'crai' : 'csi'}"
    }
    """
    touch ${prefix}.${extension}
    ${create_index}
    """
}
