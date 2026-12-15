// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_RECODE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        plink_recode_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        ped: files("*.ped", optional: true),
        map: files("*.map", optional: true),
        txt: files("*.txt", optional: true),
        raw: file("*.raw", optional: true),
        traw: file("*.traw", optional: true),
        beagledat: file("*.beagle.dat", optional: true),
        chrdat: files("*.chr-*.dat", optional: true),
        chrmap: files(".*chr-*.map", optional: true),
        geno: file("*.recode.geno.txt", optional: true),
        pheno: file("*.recode.pheno.txt", optional: true),
        pos: file("*.recode.pos.txt", optional: true),
        phase: files("*.recode.phase.inp", optional: true),
        info: files("*.info", optional: true),
        lgen: file("*.lgen", optional: true),
        list: file("*.list", optional: true),
        gen: file("*.gen", optional: true),
        gengz: file("*.gen.gz", optional: true),
        sample: file("*.sample", optional: true),
        rlist: file("*.rlist", optional: true),
        strctin: file("*.strct_in", optional: true),
        tped: file("*.tped", optional: true),
        tfam: file("*.tfam", optional: true),
        vcf: file("*.vcf", optional: true),
        vcfgz: file("*.vcf.gz", optional: true),
    )

    script:
    def args = plink_recode_args ?: ''
    def prefix = output_prefix ?: id

    """
    plink \\
        --bed ${bed}  \\
        --bim ${bim}  \\
        --fam ${fam}  \\
        --threads ${task.cpus} \\
        --recode \\
        ${args} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.ped
    touch ${prefix}.map
    """
}
