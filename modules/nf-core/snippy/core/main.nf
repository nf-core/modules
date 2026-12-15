// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNIPPY_CORE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: List<Path>,
        aligned_fa: List<Path>,
        reference: Path,
        snippy_core_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aln: file("${prefix}.aln"),
        full_aln: file("${prefix}.full.aln"),
        tab: file("${prefix}.tab"),
        vcf: file("${prefix}.vcf"),
        txt: file("${prefix}.txt"),
    )

    script:
    def args = snippy_core_args ?: ''
    prefix = output_prefix ?: id
    def is_compressed = reference.getName().endsWith(".gz") ? true : false
    def reference_name = reference.getName().replace(".gz", "")
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${reference} > ${reference_name}
    fi

    # Collect samples into necessary folders
    mkdir samples
    find . -name "*.vcf" | sed 's/\\.vcf\$//' | xargs -I {} bash -c 'mkdir samples/{}'
    find . -name "*.vcf" | sed 's/\\.vcf\$//' | xargs -I {} bash -c 'cp -L {}.vcf samples/{}/{}.vcf'
    find . -name "*.aligned.fa" | sed 's/\\.aligned.fa\$//' | xargs -I {} bash -c 'cp -L {}.aligned.fa samples/{}/{}.aligned.fa'

    # Run snippy-core
    snippy-core \\
        ${args} \\
        --ref ${reference_name} \\
        --prefix ${prefix} \\
        samples/*
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir samples/
    touch ${prefix}.aln
    touch ${prefix}.full.aln
    touch ${prefix}.tab
    touch ${prefix}.vcf
    touch ${prefix}.txt
    """
}
