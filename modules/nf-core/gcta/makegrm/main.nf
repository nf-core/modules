// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_MAKEGRM {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mfile: Path,
        bed_pgen: List<Path>,
        bim_pvar: Set<Path>,
        fam_psam: Set<Path>,
        gcta_makegrm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        grm_files: files("*.grm.*"),
    )

    script:
    def args = gcta_makegrm_args ?: ''
    def prefix = output_prefix ?: id
    def genotype_extension = bed_pgen[0].name.tokenize('.').last()
    def multi_file_flag = genotype_extension == 'pgen' ? '--mpfile' : '--mbfile'
    """
    gcta \\
        ${multi_file_flag} ${mfile} \\
        --make-grm \\
        --thread-num ${task.cpus} \\
        --out ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.grm.id
    touch ${prefix}.grm.bin
    touch ${prefix}.grm.N.bin
    """
}
