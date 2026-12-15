// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MODKIT_PILEUP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path?,
        fai: Path?,
        bed: Path?,
        modkit_pileup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedgz: files("*.bed.gz", optional: true),
        log: file("*.log", optional: true),
    )

    script:
    def args = modkit_pileup_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--ref ${fasta}" : ""
    def include_bed = bed ? "--include-bed ${bed}" : ''

    """
    modkit \\
        pileup \\
        ${args} \\
        --bgzf \\
        --bgzf-threads ${task.cpus} \\
        --threads ${task.cpus} \\
        --prefix ${prefix} \\
        ${reference} \\
        ${include_bed} \\
        ${bam} \\
        ${prefix}.tmp

    if test -d ${prefix}.tmp; then
        for file in ${prefix}.tmp/*; do
            if test -f \$file; then
                mv \$file \$(basename \$file)
            fi
        done
    else
        mv ${prefix}.tmp ${prefix}.bed.gz
    fi
    """

    stub:
    def args = modkit_pileup_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.bed.gz
    touch ${prefix}.log
    """
}
