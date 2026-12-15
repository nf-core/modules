// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIREO {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cell_data: Path?,
        n_donor: Integer,
        donor_file: Path,
        vartrix_data: Path?,
        vireo_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file('*_summary.tsv'),
        donor_ids: file('*_donor_ids.tsv'),
        prob_singlets: file('*_prob_singlet.tsv.gz'),
        prob_doublets: file('*_prob_doublet.tsv.gz'),
        genotype_vcf: file('*_GT_donors.vireo.vcf.gz', optional: true),
        filtered_variants: file('*_filtered_variants.tsv', optional: true),
    )

    script:
    def args = vireo_args ?: ''
    // hardcode a default random seed
    if (!(args ==~ /.*--randSeed.*/)) {
        args += " --randSeed 42"
    }
    // use the same randSeed of vireo for GTbarcode if specified in args
    def matcher = (args =~ /(--randSeed\s+\d+)/)
    def randSeed_GTbarcode = matcher ? matcher[0][1] : ''
    def prefix = output_prefix ?: id
    def input = cell_data ? "-c ${cell_data}" : "--vartrixData ${vartrix_data}"

    """
    vireo \\
        ${input} \\
        -N ${n_donor} \\
        -d ${donor_file} \\
        -p ${task.cpus} \\
        -o . \\
        ${args}

    mv summary.tsv ${prefix}_summary.tsv
    mv donor_ids.tsv ${prefix}_donor_ids.tsv
    mv prob_singlet.tsv.gz ${prefix}_prob_singlet.tsv.gz
    mv prob_doublet.tsv.gz ${prefix}_prob_doublet.tsv.gz
    if [[ -f GT_donors.vireo.vcf.gz ]]; then
        mv GT_donors.vireo.vcf.gz "${prefix}_GT_donors.vireo.vcf.gz"
        GTbarcode -i ${prefix}_GT_donors.vireo.vcf.gz -o ./${prefix}_filtered_variants.tsv ${randSeed_GTbarcode}
    fi
    """

    stub:
    def args = vireo_args ?: ''
    def prefix = output_prefix ?: id
    def optional_files = ''
    if (args.contains('--forceLearnGT')) {
        optional_files = """
        echo "" | gzip > ${prefix}_GT_donors.vireo.vcf.gz
        touch ${prefix}_filtered_variants.tsv
        """
    }

    """
    touch ${prefix}_summary.tsv
    touch ${prefix}_donor_ids.tsv
    echo "" | gzip > ${prefix}_prob_singlet.tsv.gz
    echo "" | gzip > ${prefix}_prob_doublet.tsv.gz

    ${optional_files}
    """
}
