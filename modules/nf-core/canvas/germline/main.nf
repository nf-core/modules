// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CANVAS_GERMLINE {
    tag id
    label 'process_high'

    container "quay.io/nf-core/canvas:1.40.0"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        germline_snv_vcf: Path,
        male_ploidy_vcf: Path,
        female_ploidy_vcf: Path,
        genomedir: Path,
        reference: Path,
        filter13: Path,
        sex: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        covandvarfreq: file("${prefix}.CoverageAndVariantFrequency.txt")
    )

    script:
    prefix = output_prefix ?: id
    def ploidy_vcf = (sex == 'male') ? male_ploidy_vcf : female_ploidy_vcf
    """
    PLOIDYVCF=\$(mod_sex_vcf.py ${ploidy_vcf} ${prefix} ./)

    SNV_VCF=${germline_snv_vcf}
    if [[ ${germline_snv_vcf} == *.gz ]]; then
        gunzip -c ${germline_snv_vcf} > snv_input.vcf
        SNV_VCF=snv_input.vcf
    fi

    mkdir -p Sequence
    ln -s \$(realpath ${genomedir}) Sequence/WholeGenomeFasta

    Canvas SmallPedigree-WGS \\
        --bam=${bam} \\
        --sample-b-allele-vcf=\$SNV_VCF \\
        --ploidy-vcf=\$PLOIDYVCF \\
        -g ./Sequence/WholeGenomeFasta \\
        -r ${reference} \\
        -f ${filter13} \\
        -o ./

    if [ -f CNV.vcf.gz ]; then
        gunzip CNV.vcf.gz
    fi

    grep -v 'Canvas:REF' CNV.vcf | bgzip > ${prefix}.vcf.gz

    find . -name "CNV.CoverageAndVariantFrequency.txt" | head -1 | xargs -I{} cp {} ./${prefix}.CoverageAndVariantFrequency.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.CoverageAndVariantFrequency.txt
    """
}
