// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SENTIEONCLI_DNASCOPELONGREAD {
    tag "${meta.id}"
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"
    container "docker.io/sentieon/sentieon-cli:2.1.0-0"

    input:
    tuple val(meta), path(sample_input), path(sample_index), path(diploid_intervals_bed), path(haploid_intervals_bed)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fai)
    tuple val(meta4), path(model_bundle)
    tuple val(meta5), path(dbsnp)
    tuple val(meta6), path(dbsnp_tbi)
    tuple val(meta7), path(pop_vcf)
    tuple val(meta8), path(pop_vcf_tbi)
    val tech

    output:
    tuple val(meta), path("${prefix}.vcf.gz"),       emit: vcf
    tuple val(meta), path("${prefix}.vcf.gz.tbi"),   emit: vcf_tbi
    tuple val(meta), path("${prefix}.g.vcf.gz"),     emit: gvcf, optional: true
    tuple val(meta), path("${prefix}.g.vcf.gz.tbi"), emit: gvcf_tbi, optional: true
    tuple val("${task.process}"), val('sentieon-cli'), eval('sentieon-cli --version'), topic: versions, emit: versions_sentieon_cli
    tuple val("${task.process}"), val('sentieon'), eval("sentieon driver --version 2>&1 | sed 's/^sentieon-genomics-//'"), topic: versions, emit: versions_sentieon

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def diploid_bed_arg = diploid_intervals_bed ? "--bed ${diploid_intervals_bed}" : ""
    def haploid_bed_arg = haploid_intervals_bed ? "--haploid_bed ${haploid_intervals_bed}" : ""
    def dbsnp_arg = dbsnp ? "--dbsnp ${dbsnp}" : ""
    def pop_vcf_arg = pop_vcf ? "--pop_vcf ${pop_vcf}" : ""
    """
    if [[ -n "\${SENTIEON_LICENSE_BASE64:-}" ]]; then
        export SENTIEON_LICENSE="\$(mktemp)"
        trap 'rm -f "\$SENTIEON_LICENSE"' EXIT
        printf '%s' "\$SENTIEON_LICENSE_BASE64" | base64 -d > "\$SENTIEON_LICENSE"
    fi

    sentieon-cli dnascope-longread \\
        -t ${task.cpus} \\
        --tech ${tech} \\
        --reference ${fasta} \\
        --sample_input ${sample_input} \\
        --model_bundle ${model_bundle} \\
        ${diploid_bed_arg} \\
        ${haploid_bed_arg} \\
        ${dbsnp_arg} \\
        ${pop_vcf_arg} \\
        --skip_mosdepth \\
        --skip_cnv \\
        --skip_svs \\
        ${args} \\
        ${prefix}.vcf.gz
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def gvcf = args.tokenize().intersect(['-g', '--gvcf']) ? """
        echo "" | gzip > ${prefix}.g.vcf.gz
        touch ${prefix}.g.vcf.gz.tbi
        """ : ""
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    ${gvcf}
    """
}
