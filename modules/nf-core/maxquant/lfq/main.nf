// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAXQUANT_LFQ {
    tag id
    label 'process_long'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        paramfile: Path,
        raw: List<Path>,
        maxquant_lfq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        maxquant_txt: files("${prefix}/*.txt"),
    )

    script:
    def args = maxquant_lfq_args ?: ''
    prefix = output_prefix ?: id
    """
    sed \"s_<numThreads>.*_<numThreads>${task.cpus}</numThreads>_\" ${paramfile} > mqpar_changed.xml
    sed -i \"s|PLACEHOLDER|\$PWD/|g\" mqpar_changed.xml

    mkdir ${prefix}
    maxquant \\
        ${args} \\
        mqpar_changed.xml
    mv combined/txt/*.txt ${prefix}/
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch '${prefix}/Oxidation (M)Sites.txt'
    touch ${prefix}/allPeptides.txt
    touch ${prefix}/evidence.txt
    touch ${prefix}/matchedFeatures.txt
    touch ${prefix}/modificationSpecificPeptides.txt
    touch ${prefix}/ms3Scans.txt
    touch ${prefix}/msScans.txt
    touch ${prefix}/msms.txt
    touch ${prefix}/msmsScans.txt
    touch ${prefix}/mzRange.txt
    touch ${prefix}/parameters.txt
    touch ${prefix}/peptides.txt
    touch ${prefix}/proteinGroups.txt
    touch ${prefix}/summary.txt
    """
}
