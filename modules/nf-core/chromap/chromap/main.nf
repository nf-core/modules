// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHROMAP_CHROMAP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        fasta: Path,
        index: Path,
        barcodes: List<Path>?,
        whitelist: Path?,
        chr_order: Path?,
        pairs_chr_order: Path?,
        chromap_chromap_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed.gz", optional: true),
        bam: file("*.bam", optional: true),
        tagAlign: file("*.tagAlign.gz", optional: true),
        pairs: file("*.pairs.gz", optional: true),
    )

    script:
    def args = chromap_chromap_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def file_extension = args.contains("--SAM") ? 'sam' : args.contains("--TagAlign") ? 'tagAlign' : args.contains("--pairs") ? 'pairs' : 'bed'
    def has_barcodes = barcodes != null && !barcodes.isEmpty()
    def barcode_args = has_barcodes ? ["-b ${barcodes.join(',')}"] : []
    def whitelist_args = has_barcodes && whitelist != null ? ["--barcode-whitelist ${whitelist}"] : []
    def chr_order_args = chr_order != null ? ["--chr-order ${chr_order}"] : []
    def pairs_chr_order_args = pairs_chr_order != null ? ["--pairs-natural-chr-order ${pairs_chr_order}"] : []
    def args_list = args.tokenize() + barcode_args + whitelist_args + chr_order_args + pairs_chr_order_args
    def final_args = args_list.join(' ')
    def compression_cmds = "gzip -n ${prefix}.${file_extension}"
    if (args.contains("--SAM")) {
        compression_cmds = """
        samtools view ${args2} -@ ${task.cpus} -bh \\
            -o ${prefix}.bam ${prefix}.${file_extension}
        rm ${prefix}.${file_extension}
        """
    }
    if (single_end) {
        """
        chromap \\
            ${final_args} \\
            -t ${task.cpus} \\
            -x ${index} \\
            -r ${fasta} \\
            -1 ${reads.join(',')} \\
            -o ${prefix}.${file_extension}

        ${compression_cmds}
        """
    }
    else {
        """
        chromap \\
            ${final_args} \\
            -t ${task.cpus} \\
            -x ${index} \\
            -r ${fasta} \\
            -1 ${reads[0]} \\
            -2 ${reads[1]} \\
            -o ${prefix}.${file_extension}

        ${compression_cmds}
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.bed.gz
    touch ${prefix}.bam
    echo "" | gzip > ${prefix}.tagAlign.gz
    echo "" | gzip > ${prefix}.pairs.gz
    """
}
