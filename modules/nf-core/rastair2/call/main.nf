// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR2_CALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        index: Path,
        mbias_cutoffs: List<Path>?,
        fasta: Path,
        fai: Path,
        rastair2_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
        bed: file("*.bed.gz"),
        bed_tbi: file("*.bed.gz.tbi"),
    )

    script:
    def args = rastair2_call_args ?: ''
    def prefix = output_prefix ?: id
    // Single-end reads carry no pairing flags: strand comes from the alignment direction alone.
    def unpaired = single_end ? '--unpaired' : ''
    if (mbias_cutoffs && mbias_cutoffs.size() > 1) {
        error("rastair2/call takes one M-bias cutoffs file per sample, got ${mbias_cutoffs.size()}: restrict rastair2/mbias to one contig with --region")
    }
    // rastair2/mbias writes one line per strand with data (OT, then OB): trim only when both are there
    def trim = mbias_cutoffs ? "\$([ \$(grep -c . ${mbias_cutoffs[0]}) -eq 2 ] && sed '1s/^/--nOT /; 2s/^/--nOB /' ${mbias_cutoffs[0]})" : ''
    """
    rastair call \\
        ${args} \\
        ${unpaired} \\
        ${trim} \\
        --threads ${task.cpus} \\
        --fasta-file ${fasta} \\
        --vcf ${prefix}.vcf.gz \\
        --bed ${prefix}.bed.gz \\
        ${bam}

    tabix -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    echo "" | gzip > ${prefix}.bed.gz
    touch ${prefix}.bed.gz.tbi
    """
}
