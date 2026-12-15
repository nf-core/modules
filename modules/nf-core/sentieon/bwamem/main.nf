// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_BWAMEM {
    tag id
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        index: Path,
        fasta: Path,
        fasta_fai: Path,
        sentieon_bwamem_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam_and_bai: tuple(file(prefix), file("${prefix}.{bai,crai}")),
    )

    script:
    def args = sentieon_bwamem_args ?: ''
    prefix = output_prefix ?: "${id}.bam"
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""

    """
    ${sentieonLicense}
    export bwt_max_mem="${(task.memory * 0.9).toGiga()}G"

    INDEX=`find -L ./ -name "*.amb" | sed 's/.amb//'`

    sentieon bwa mem \\
        ${args} \\
        -t ${task.cpus} \\
        \$INDEX \\
        ${reads.join(' ')} \\
        | sentieon util sort -r ${fasta} -t ${task.cpus} -o ${prefix} --sam2bam -

    # Delete *.bai file if prefix ends with .cram
    if [[ "${prefix}" == *.cram ]]; then
        rm -f "${prefix}.bai"
    fi
    """

    stub:
    prefix = output_prefix ?: "${id}.bam"
    def index_ext = prefix.tokenize('.')[-1] == "bam" ? "bai" : "crai"
    """
    touch ${prefix}
    touch ${prefix}.${index_ext}
    """
}
