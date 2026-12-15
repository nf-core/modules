// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NUCLEOATAC_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path,
        fasta: Path,
        fai: Path,
        nucleoatac_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        nucpos: file("*.nucpos.bed*", optional: true),
        nucpos_redundant: file("*.nucpos.redundant.bed*", optional: true),
        nfrpos: file("*.nfrpos.bed*", optional: true),
        nucmap_combined: file("*.nucmap_combined.bed*", optional: true),
        occpeaks: file("*.occpeaks.bed*", optional: true),
        occupancy: file("*.occ.bedgraph*", optional: true),
        occupancy_lower_bound: file("*.occ.lower_bound.bedgraph*", optional: true),
        occupancy_upper_bound: file("*.occ.upper_bound.bedgraph*", optional: true),
        signal: file("*.nucleoatac_signal.bedgraph*", optional: true),
        signal_smooth: file("*.nucleoatac_signal.smooth.bedgraph*", optional: true),
        fragment_sizes: file("*.fragmentsizes.txt", optional: true),
        nuc_dist: file("*.nuc_dist.txt", optional: true),
        vmat: file("*.VMat", optional: true),
        plots: files("*.eps", optional: true),
    )

    script:
    def args = nucleoatac_run_args ?: ''
    def args_line = args ? " \\\n        ${args}" : ''
    def prefix = output_prefix ?: id
    """
    ln -s ${bam} ${prefix}.bam
    if [[ "${bai}" == *.csi ]]; then
        ln -s ${bai} ${prefix}.bam.csi
    else
        ln -s ${bai} ${prefix}.bam.bai
    fi

    nucleoatac run \\
        --bed ${bed} \\
        --bam ${prefix}.bam \\
        --fasta ${fasta} \\
        --out ${prefix} \\
        --cores ${task.cpus}${args_line}

    for file in ${prefix}*.bed ${prefix}*.bedgraph; do
        if [[ -f "\$file" ]]; then
            gzip -f "\$file"
        fi
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.nucpos.bed.gz
    echo "" | gzip > ${prefix}.nucpos.redundant.bed.gz
    echo "" | gzip > ${prefix}.nfrpos.bed.gz
    echo "" | gzip > ${prefix}.nucmap_combined.bed.gz
    echo "" | gzip > ${prefix}.occpeaks.bed.gz
    echo "" | gzip > ${prefix}.occ.bedgraph.gz
    echo "" | gzip > ${prefix}.occ.lower_bound.bedgraph.gz
    echo "" | gzip > ${prefix}.occ.upper_bound.bedgraph.gz
    echo "" | gzip > ${prefix}.nucleoatac_signal.bedgraph.gz
    echo "" | gzip > ${prefix}.nucleoatac_signal.smooth.bedgraph.gz
    printf "insert_size\\tcount\\n150\\t1\\n" > ${prefix}.fragmentsizes.txt
    printf "insert_size\\tdensity\\n150\\t1\\n" > ${prefix}.nuc_dist.txt
    printf "position\\tsignal\\n0\\t0\\n" > ${prefix}.VMat
    touch ${prefix}.nuc_dist.eps ${prefix}.occ_fit.eps
    """
}
