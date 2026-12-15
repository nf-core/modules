// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STROBEALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fasta: Path?,
        index: Path?,
        sort_bam: Boolean,
        strobealign_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        cram: file("*.cram", optional: true),
        csi: file("*.csi", optional: true),
        crai: file("*.crai", optional: true),
        paf: file("*.paf.gz", optional: true),
        tsv: file("*.tsv.gz", optional: true),
        sti: file("*.sti", optional: true),
    )

    script:
    def args = strobealign_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id

    // Determine output file extension and command
    def samtools_command = sort_bam ? 'sort' : 'view'
    def extension = args.contains("-x")
        ? "paf"
        : args.contains("--aemb")
            ? "tsv"
            : args.contains("--create-index")
                ? "sti"
                : args2.contains("--output-fmt cram")
                    ? "cram"
                    : sort_bam && args2.contains("-O cram")
                        ? "cram"
                        : !sort_bam && args2.contains("-C")
                            ? "cram"
                            : "bam"
    def reference = fasta && extension == "cram" ? "--reference ${fasta}" : ""
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }
    def output_cmd = extension == "bam" || extension == "cram"
        ? "samtools ${samtools_command} ${args2} ${reference} --threads ${task.cpus} -o ${prefix}.${extension} -"
        : extension == "paf"
            ? "pigz ${args2} > ${prefix}.paf.gz"
            : extension == "tsv"
                ? "pigz ${args2} > ${prefix}.tsv.gz"
                : extension == "sti"
                    ? "tee ${prefix}.log > /dev/null"
                    : ""
    if (!output_cmd) {
        error("Unable to determine output command for extension: ${extension}")
    }

    """
    strobealign \\
        ${args} \\
        -t ${task.cpus} \\
        ${fasta?.name ?: ''} \\
        ${reads.join(' ')} \\
        | ${output_cmd}
    """

    stub:
    def args = strobealign_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("-x")
        ? "paf"
        : args.contains("--aemb")
            ? "tsv"
            : args2.contains("--output-fmt cram")
                ? "cram"
                : sort_bam && args2.contains("-O cram")
                    ? "cram"
                    : !sort_bam && args2.contains("-C")
                        ? "cram"
                        : "bam"

    """
    touch ${prefix}.${extension}
    touch ${prefix}.csi
    touch ${prefix}.crai
    echo "" | gzip > ${prefix}.paf.gz
    echo "" | gzip > ${prefix}.tsv.gz
    touch ${prefix}.sti
    """
}
