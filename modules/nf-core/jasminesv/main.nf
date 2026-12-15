// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JASMINESV {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        bams: Set<Path>?,
        bais: Set<Path>?,
        sample_dists: Path?,
        fasta: Path?,
        fasta_fai: Path?,
        chr_norm: Path?,
        jasminesv_args: String?,
        jasminesv_args2: String?,
        bgzip_args: String?,
        bgzip_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = jasminesv_args ?: ''
    def args2 = jasminesv_args2 ?: ''
    def args3 = bgzip_args ?: ''
    def args4 = bgzip_args2 ?: ''
    def prefix = output_prefix ?: id

    def make_bam = bams ? "ls *.bam > bams.txt" : ""
    def bam_argument = bams ? "bam_list=bams.txt" : ""
    def iris_argument = args2 != '' ? "iris_args=${args2}" : ""
    def sample_dists_argument = sample_dists ? "sample_dists=${sample_dists}" : ""
    def chr_norm_argument = chr_norm ? "chr_norm_file=${chr_norm}" : ""

    def first_vcf = vcfs[0].name.replaceAll(".gz\$", "")
    def unzip_inputs = vcfs.collect { vcf -> vcf.name.endsWith(".vcf.gz") ? "    bgzip -d --threads ${task.cpus} ${args4} ${vcf}" : "" }.join("\n")
    // With --output_genotypes Jasmine names the sample columns "<file index>_<sample>", so a header-only output must list them the same way
    def output_genotypes = args.contains("--output_genotypes")

    if (vcfs.any { vcf -> "${vcf}".startsWith("${prefix}.vcf") }) {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }

    """
    ${unzip_inputs}

    ls *.vcf > vcfs.txt
    ${make_bam}

    jasmine \\
        file_list=vcfs.txt \\
        out_file=${prefix}.vcf \\
        threads=${task.cpus} \\
        genome_file=${fasta?.name ?: ''} \\
        ${bam_argument} \\
        ${iris_argument} \\
        ${sample_dists_argument} \\
        ${chr_norm_argument} \\
        ${args}

    if [ -s ${prefix}.vcf ]; then
        echo "The file is not empty"
        bgzip --threads ${task.cpus} ${args3} ${prefix}.vcf
    elif ${output_genotypes}; then
        echo "The file is empty, using the header of the first VCF with the samples of all VCFs as output file"
        {
            grep '^##' ${first_vcf}
            printf '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT'
            index=0
            while read -r vcf; do
                for sample in \$(grep '^#CHROM' "\${vcf}" | cut -f 10-); do
                    printf '\\t%s_%s' "\${index}" "\${sample}"
                done
                index=\$((index + 1))
            done < vcfs.txt
            echo
        } | bgzip --threads ${task.cpus} ${args3} > ${prefix}.vcf.gz
    else
        echo "The file is empty, using the header of the first VCF as output file"
        cat ${first_vcf} | grep "#" | bgzip --threads ${task.cpus} ${args3} > ${prefix}.vcf.gz
    fi
    """

    stub:
    def prefix = output_prefix ?: id

    if (vcfs.any { vcf -> "${vcf}".startsWith("${prefix}.vcf") }) {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }

    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
