// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIDSS_SOMATICFILTER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        pondir: Path?,
        gridss_somaticfilter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        high_conf_sv: file("*.high_confidence_somatic.vcf.bgz"),
        all_sv: file("*.all_somatic.vcf.bgz")
    )

    script:
    def args = gridss_somaticfilter_args ?: ''
    def prefix = output_prefix ?: id
    def pondir_command = pondir ? "--pondir ${pondir}" : ""
    """
    ## There is a R version issue in the current (2.13.2) bioconda implementation that is hard to pin down
    ## The gridss_somatic_filter wrapper inside the bioconda container hardcodes scriptdir, but we can override that

    #/usr/local/share/gridss-2.13.2-0
    #/opt/conda/share/gridss-2.13.2-4

    #FILE=\$(find / 2>/dev/null -type f -name gridss_somatic_filter)
    #echo \$FILE
    #ORIGDIR=\$(basename \$FILE )
    #echo \$ORIGDIR

    # Find the script and its directory in both conda and docker environments
    SCRIPT_PATH=\$(find / -name libgridss.R 2>/dev/null | head -n 1)

    if [ -z "\$SCRIPT_PATH" ]; then
        echo "Error: libgridss.R not found"
        exit 1
    fi

    # Extract the directory containing the script
    SCRIPT_DIR=\$(dirname "\$SCRIPT_PATH")

    echo "libgridss.R found in directory: \$SCRIPT_DIR"

    # copy the two script files from the container into the working directory
    cp \${SCRIPT_DIR}/libgridss.R .
    cp \${SCRIPT_DIR}/gridss.config.R .

    # end the libgridss.R script based on https://github.com/PapenfussLab/gridss/issues/635
    # This adds as.character() around the expression on line 780.
    sed -i '780s/VariantAnnotation::fixed(vcf)\$ALT/as.character(&)/' libgridss.R

    # need to then pass a different --scriptdir
    \${SCRIPT_DIR}/gridss_somatic_filter \\
        --input ${vcf} \\
        ${pondir_command} \\
        --output ${prefix}.high_confidence_somatic.vcf \\
        --fulloutput ${prefix}.all_somatic.vcf \\
        --scriptdir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | bgzip > ${prefix}.high_confidence_somatic.vcf.bgz
    echo "" | bgzip > ${prefix}.all_somatic.vcf.bgz
    """
}
