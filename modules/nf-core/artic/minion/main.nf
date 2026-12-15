// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARTIC_MINION {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        model_dir: Path?,
        fasta: Path,
        bed: Path,
        hdf5_plugin_path: Path?,
        model: String,
        artic_minion_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${prefix}.*"),
        bam: file("${prefix}.sorted.bam"),
        bai: file("${prefix}.sorted.bam.bai"),
        bam_primertrimmed: file("${prefix}.primertrimmed.rg.sorted.bam"),
        bai_primertrimmed: file("${prefix}.primertrimmed.rg.sorted.bam.bai"),
        fasta: file("${prefix}.consensus.fasta"),
        vcf: file("${prefix}.pass.vcf.gz"),
        tbi: file("${prefix}.pass.vcf.gz.tbi"),
        json: file("*.json", optional: true),
    )

    script:
    def args = artic_minion_args ?: ''
    prefix = output_prefix ?: id

    def model_dir_val = model_dir ? "${model_dir}" : "\$(which artic | sed 's/artic/models/')"
    def hd5_plugin_path = hdf5_plugin_path ? "${hdf5_plugin_path}" : "/usr/local/lib/python3.6/site-packages/ont_fast5_api/vbz_plugin"
    """
    export HDF5_PLUGIN_PATH=${hd5_plugin_path}

    artic \\
        minion \\
        ${args} \\
        --threads ${task.cpus} \\
        --read-file ${fastq} \\
        --bed ${bed} \\
        --ref ${fasta} \\
        --model-dir ${model_dir_val} \\
        --model ${model} \\
        ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    gzip() { pigz; }

    touch ${prefix}.1.vcf
    touch ${prefix}.2.vcf
    touch ${prefix}.unmatched.vcf

    touch ${prefix}.alignreport.tsv
    touch ${prefix}.amplicon_depths.tsv
    touch ${prefix}.amplicons.tsv

    touch ${prefix}.consensus.fasta
    touch ${prefix}.coverage_mask.txt

    touch ${prefix}.fail.vcf
    touch ${prefix}.ignore.vcf

    touch ${prefix}.merged.vcf
    echo "" | gzip > ${prefix}.merged.vcf.gz
    touch ${prefix}.merged.vcf.gz.tbi

    touch ${prefix}.minion.log.txt
    touch ${prefix}.overlaps.tsv

    echo "" | gzip > ${prefix}.normalised.vcf.gz
    touch ${prefix}.normalised.vcf.gz.tbi

    touch ${prefix}.pass.vcf
    echo "" | gzip > ${prefix}.pass.vcf.gz
    touch ${prefix}.pass.vcf.gz.tbi

    touch ${prefix}.preconsensus.fasta
    touch ${prefix}.preconsensus.fasta.fai
    touch ${prefix}.pre-normalisation.coverage.tsv
    touch ${prefix}.post-normalisation.coverage.tsv

    touch ${prefix}.primers.vcf
    touch ${prefix}.primersitereport.txt
    touch ${prefix}.primer_pairs.tsv
    touch ${prefix}.primertrimmed.rg.sorted.bam
    touch ${prefix}.primertrimmed.rg.sorted.bam.bai

    touch ${prefix}.sorted.bam
    touch ${prefix}.sorted.bam.bai
    touch ${prefix}.split_reads.tsv
    touch ${prefix}.summary.tsv
    """
}
