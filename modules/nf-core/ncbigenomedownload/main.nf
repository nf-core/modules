// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NCBIGENOMEDOWNLOAD {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        accessions: Path?,
        taxids: Path?,
        groups: String,
        ncbigenomedownload_args: String?
    )

    output:
    record(
        id: id,
        gbk: files("*_genomic.gbff.gz", optional: true),
        fna: files("*_genomic.fna.gz", optional: true),
        rm: files("*_rm.out.gz", optional: true),
        features: files("*_feature_table.txt.gz", optional: true),
        gff: files("*_genomic.gff.gz", optional: true),
        faa: files("*_protein.faa.gz", optional: true),
        gpff: files("*_protein.gpff.gz", optional: true),
        wgs_gbk: files("*_wgsmaster.gbff.gz", optional: true),
        cds: files("*_cds_from_genomic.fna.gz", optional: true),
        rna: files("*_rna.fna.gz", optional: true),
        rna_fna: files("*_rna_from_genomic.fna.gz", optional: true),
        report: files("*_assembly_report.txt", optional: true),
        stats: files("*_assembly_stats.txt", optional: true),
    )

    script:
    def args = ncbigenomedownload_args ?: ''
    def accessions_opt = accessions ? "-A ${accessions}" : ""
    def taxids_opt = taxids ? "-t ${taxids}" : ""
    """
    ncbi-genome-download \\
        ${args} \\
        ${accessions_opt} \\
        ${taxids_opt} \\
        --output-folder ./ \\
        --flat-output \\
        --parallel ${task.cpus} \\
        ${groups}

    # NCBI can return an HTML error page (e.g. 503) saved under the expected .gz name
    for f in *.gz; do
        [ -e "\$f" ] || continue
        if ! gzip -t "\$f" 2>/dev/null; then
            echo "ERROR: \$f is not a valid gzip file (NCBI may have returned an error page):" >&2
            head -c 500 "\$f" >&2
            exit 1
        fi
    done
    """

    stub:
    """
    echo "" | gzip > test_genomic.gbff.gz
    echo "" | gzip > test_genomic.fna.gz
    echo "" | gzip > test_rm.out.gz
    echo "" | gzip > test_feature_table.txt.gz
    echo "" | gzip > test_genomic.gff.gz
    echo "" | gzip > test_protein.faa.gz
    echo "" | gzip > test_protein.gpff.gz
    echo "" | gzip > test_wgsmaster.gbff.gz
    echo "" | gzip > test_cds_from_genomic.fna.gz
    echo "" | gzip > test_rna.fna.gz
    echo "" | gzip > test_rna_from_genomic.fna.gz
    touch test_assembly_report.txt
    touch test_assembly_stats.txt
    """
}
