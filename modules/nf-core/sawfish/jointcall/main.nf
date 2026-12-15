// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAWFISH_JOINTCALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sample_dirs: List<Path>,
        fasta: Path,
        bams: List<Path>,
        bais: List<Path>,
        sample_csv: Path?,
        sawfish_jointcall_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*/*_genotyped.sv.vcf.gz"),
        tbi: file("*/*_genotyped.sv.vcf.gz.tbi"),
        bam: files("*/contig.alignment.bam"),
        bam_index: files("*/contig.alignment.bam.csi"),
        stats: files("*/run.stats.json"),
        depth_bw: files("*/samples/*/depth.bw"),
        copynum_bedgraph: files("*/samples/*/copynum.bedgraph", optional: true),
        gc_bias_corrected_depth_bw: files("*/samples/*/gc_bias_corrected_depth.bw", optional: true),
        copynum_summary: files("*/samples/*/copynum.summary.json", optional: true),
        maf_bw: files("*/samples/*/maf.bw", optional: true),
        log: files("*/sawfish.log"),
    )

    script:
    def args = sawfish_jointcall_args ?: ''
    def prefix = output_prefix ?: id
    def sample_args = sample_csv ? '' : sample_dirs.toSorted { dir -> dir.name }.collect { dir -> "--sample ${dir}" }.join(' ')
    def sample_csv_arg = sample_csv ? "--sample-csv ${sample_csv}" : ""
    if (sample_args && sample_csv_arg) {
        error("--sample-csv cannot be used together with --sample; choose one input method.")
    }
    """
    sawfish \\
        joint-call \\
        --threads ${task.cpus} \\
        --ref ${fasta} \\
        ${sample_args} \\
        ${args} \\
        ${sample_csv_arg} \\
        --output-dir ${prefix}

    # Rename the output files to include prefix
    if [ -f ${prefix}/genotyped.sv.vcf.gz ]; then
        mv ${prefix}/genotyped.sv.vcf.gz ${prefix}/${prefix}_genotyped.sv.vcf.gz
    fi
    if [ -f ${prefix}/genotyped.sv.vcf.gz.tbi ]; then
        mv ${prefix}/genotyped.sv.vcf.gz.tbi ${prefix}/${prefix}_genotyped.sv.vcf.gz.tbi
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    // Relative paths are resolved with respect to the pipeline's working directory and task.workDir is unavailable.
    // It's more straightforward to construct the path for maf.mpack here and test for its existence in the script
    def maf_mpack = sample_dirs[0].resolve("maf.mpack")
    """
    mkdir -p ${prefix}/samples/sample0001_test/
    echo "" | gzip > ${prefix}/${prefix}_genotyped.sv.vcf.gz
    touch ${prefix}/${prefix}_genotyped.sv.vcf.gz.tbi
    touch ${prefix}/contig.alignment.bam
    touch ${prefix}/contig.alignment.bam.csi
    touch ${prefix}/run.stats.json
    touch ${prefix}/sawfish.log
    touch ${prefix}/samples/sample0001_test/copynum.bedgraph
    touch ${prefix}/samples/sample0001_test/depth.bw
    touch ${prefix}/samples/sample0001_test/gc_bias_corrected_depth.bw
    touch ${prefix}/samples/sample0001_test/copynum.summary.json

    # Output maf.bw if and only if maf.mpack exists in the input sample directory
    if [ -f ${maf_mpack} ]; then touch ${prefix}/samples/sample0001_test/maf.bw; fi
    """
}
