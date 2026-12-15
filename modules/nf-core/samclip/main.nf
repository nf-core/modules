// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMCLIP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        reference: Path,
        reference_index: Path,
        samclip_args: String?,
        samtools_sort_args: String?,
        samtools_fixmate_args: String?,
        samtools_sort_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*.{bam,cram}"),
    )

    script:
    def args = samclip_args ?: '' // samclip args
    def args2 = samtools_sort_args ?: '' // samtools sort (first, name sort) args
    def args3 = samtools_fixmate_args ?: '' // samtools fixmate args
    def args4 = samtools_sort_args2 ?: '' // samtools sort (second, coordinate sort) args
    def prefix = output_prefix ?: "${id}_samclip"
    def extension = args4.contains("--output-fmt cram")
        ? "cram"
        : args4.contains("-O cram")
            ? "cram"
            : args4.contains("-O CRAM")
                ? "cram"
                : "bam"
    def reference_arg = extension == "cram" ? "--reference ${reference}" : ""
    def is_compressed = reference.name.endsWith(".gz")
    def ref_filename = reference.name.replaceAll(/\.gz$/, "")

    if ("${bam}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    # decompress reference if gzipped
    if [ "${is_compressed}" = "true" ]; then
        gzip -c -d ${reference} > ${ref_filename}
    fi

    samtools view -h --output-fmt sam ${bam} | \\
    samclip ${args} --ref ${ref_filename} | \\
    samtools sort -n -O SAM ${args2} | \\
    samtools fixmate -m ${args3} - - | \\
    samtools sort ${args4} ${reference_arg} -O ${extension.toUpperCase()} -o ${prefix}.${extension}

    # clean up decompressed reference
    if [ "${is_compressed}" = "true" ]; then
        rm -f ${ref_filename}
    fi

    """

    stub:
    def args4 = samtools_sort_args2 ?: ''
    def prefix = output_prefix ?: "${id}_samclip"
    def extension = args4.contains("--output-fmt cram")
        ? "cram"
        : args4.contains("-O cram")
            ? "cram"
            : args4.contains("-O CRAM")
                ? "cram"
                : "bam"

    if ("${bam}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.${extension}

    """
}
