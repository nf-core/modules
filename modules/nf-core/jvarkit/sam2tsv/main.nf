// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JVARKIT_SAM2TSV {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        regions_file: Path?,
        fasta: Path,
        fasta_index: Path,
        fasta_dict: Path,
        jvarkit_sam2tsv_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = jvarkit_sam2tsv_args ?: ''
    def prefix = output_prefix ?: id
    def regions_opt = regions_file ? " --regions" + " '${regions_file}' " : ""

    """
    mkdir -p TMP

    jvarkit -Xmx1g -XX:-UsePerfData -Djava.io.tmpdir=TMP sam2tsv \\
        --reference "${fasta}" \\
        --output "${prefix}.tsv" \\
        ${args} \\
        ${regions_opt} \\
        "${bam}"
    rm -rf TMP
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.tsv"
    """
}
