// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MGATK_CALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        mito_fasta: Path,
        mgatk_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        outdir: file("*.mgatk", type: 'dir'),
        rds: files("*.mgatk/final/*.rds", optional: true),
        coverage: file("*.mgatk/final/*.coverage.txt.gz", optional: true),
        depth_table: file("*.mgatk/final/*.depthTable.txt", optional: true),
        counts_a: file("*.mgatk/final/*.A.txt.gz", optional: true),
        counts_c: file("*.mgatk/final/*.C.txt.gz", optional: true),
        counts_g: file("*.mgatk/final/*.G.txt.gz", optional: true),
        counts_t: file("*.mgatk/final/*.T.txt.gz", optional: true),
    )

    script:
    def args = mgatk_call_args ?: ''
    def prefix = output_prefix ?: id
    """
    ln -s ${bam} ${prefix}.bam
    if [[ "${bai}" == *.csi ]]; then
        ln -s ${bai} ${prefix}.bam.csi
    else
        ln -s ${bai} ${prefix}.bam.bai
    fi

    mgatk call \\
        --input ${prefix}.bam \\
        --output ${prefix}.mgatk \\
        --name ${prefix} \\
        --mito-genome ${mito_fasta} \\
        --ncores ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}.mgatk/final
    touch ${prefix}.mgatk/final/${prefix}.rds
    touch ${prefix}.mgatk/final/${prefix}.signac.rds
    echo "" | gzip > ${prefix}.mgatk/final/${prefix}.coverage.txt.gz
    printf "sample\\tdepth\\n${prefix}\\t0\\n" > ${prefix}.mgatk/final/${prefix}.depthTable.txt
    for base in A C G T; do
        echo "" | gzip > ${prefix}.mgatk/final/${prefix}.\${base}.txt.gz
    done
    """
}
