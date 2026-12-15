// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BINETTE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contig2bin: List<Path>?,
        bindirs: List<Path>?,
        contigs: Path,
        proteins: Path?,
        checkm2_db: Path,
        binette_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        final_bins: files("final_bins/*.fa.gz", optional: true),
        contig2bin: file("*.final_contig_to_bin.tsv"),
        input_bins_quality_reports: files("input_bins_quality_reports/*.tsv"),
        final_bins_quality_report: file("*.final_bins_quality_reports.tsv"),
    )

    script:
    def args = binette_args ?: ''
    prefix = output_prefix ?: id

    if (contig2bin && bindirs) {
        error("Error: contig2bin and bindirs both provided to Binette but they are mutually exclusive! ")
    }

    def input = contig2bin ? "--contig2bin_tables ${contig2bin.join(' ')}" : "--bin-dirs ${bindirs?.join(' ')}"
    def proteins_input = proteins ? "--proteins ${proteins}" : ""
    """
    binette \\
        ${input} \\
        --contigs ${contigs} \\
        ${proteins_input} \\
        --checkm2_db ${checkm2_db} \\
        --threads ${task.cpus} \\
        --prefix ${prefix} \\
        --outdir . \\
        ${args}

    if [ -d final_bins ]; then
        find final_bins/ -maxdepth 1 -name "*.fa" -type f -exec gzip {} \\;
    fi

    find input_bins_quality_reports/ -maxdepth 1 -name "*.tsv" -type f | while read file; do
        newname="input_bins_quality_reports/${prefix}.\$(basename "\$file")"
        mv "\$file" "\$newname"
    done

    mv final_contig_to_bin.tsv ${prefix}.final_contig_to_bin.tsv
    mv final_bins_quality_reports.tsv ${prefix}.final_bins_quality_reports.tsv
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p final_bins
    mkdir -p input_bins_quality_reports

    echo "" | gzip > final_bins/${prefix}_bin1.fa.gz
    echo "" | gzip > final_bins/${prefix}_bin2.fa.gz

    touch ${prefix}.final_contig_to_bin.tsv
    touch ${prefix}.final_bins_quality_reports.tsv
    touch input_bins_quality_reports/input_bins_1.concoct_bins.tsv
    touch input_bins_quality_reports/input_bins_1.metabat2_bins.tsv
    """
}
