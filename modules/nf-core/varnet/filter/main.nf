// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARNET_FILTER {
    tag id
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_tumor: Path,
        index_tumor: Path,
        input_normal: Path?,
        index_normal: Path?,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dbsnp: Path?,
        gnomad: Path?,
        varnet_filter_args: String?,
        output_prefix: String?
    )

    stage:

    // tumor-only germline filtering resources: varnet-filter finds them by these names in --resource_dir
    stageAs dbsnp, 'varnet_resources/GrCh38-dbSNP-build-156-common-variants-0-indexed-CHROMPOS.npz'
    stageAs gnomad, 'varnet_resources/combined_gnomAD_v4.1_genomes_exomes_dict.hg38.chunks.npz'

    output:
    record(
        id: id,
        candidates: file("${prefix}/candidates", type: 'dir'),
    )

    script:
    def args = varnet_filter_args ?: ''
    prefix = output_prefix ?: id
    def regions = intervals ? "--region_bed ${intervals}" : ""
    def normal = input_normal ? "--normal_bam ${input_normal}" : ""
    def resources = dbsnp && gnomad ? "--resource_dir varnet_resources" : ""
    if (!input_normal && !resources) {
        error("VARNET_FILTER tumor-only mode needs the dbSNP and gnomAD germline filtering resources from https://doi.org/10.6084/m9.figshare.34420128 (or varnet-download-resources).")
    }
    """
    export TF_CPP_MIN_LOG_LEVEL=3

    varnet-filter \\
        --sample_name ${prefix} \\
        ${normal} \\
        --tumor_bam ${input_tumor} \\
        --reference ${fasta} \\
        --output_dir . \\
        --processes ${task.cpus} \\
        ${regions} \\
        ${resources} \\
        ${args}

    # varnet-filter joins its batch files in directory listing order, which differs between
    # filesystems, so sort the candidates to make the output reproducible
    # (-snv or -indel in ext.args writes only one of the two files)
    for candidates in ${prefix}/candidates/*/Positions.csv; do
        LC_ALL=C sort -k1,1 -k2,2n -o \$candidates \$candidates
    done
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/candidates/snvs ${prefix}/candidates/indels
    touch ${prefix}/candidates/snvs/Positions.csv
    touch ${prefix}/candidates/indels/Positions.csv
    """
}
