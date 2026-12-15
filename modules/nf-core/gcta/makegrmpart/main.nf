// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_MAKEGRMPART {
    tag "${id}: part ${part_gcta_job} of ${nparts_gcta}"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mfile: Path,
        bed_pgen: List<Path>,
        bim_pvar: Set<Path>,
        fam_psam: Set<Path>,
        snp_group_file: Path?,
        nparts_gcta: Integer?,
        part_gcta_job: Integer?,
        gcta_makegrmpart_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        grm_files: tuple(files("*.part_${nparts}_${part}.grm.*"), nparts_gcta, part_gcta_job),
    )

    script:
    def extract_cmd = snp_group_file ? "--extract ${snp_group_file}" : ''
    nparts = nparts_gcta ?: 1
    part = part_gcta_job ?: 1
    def extra_args = gcta_makegrmpart_args ?: ''
    def prefix = output_prefix ?: id
    def genotype_extension = bed_pgen[0].name.tokenize('.').last()
    def multi_file_flag = genotype_extension == 'pgen' ? '--mpfile' : '--mbfile'

    """
    gcta \\
        ${multi_file_flag} ${mfile} \\
        --make-grm-part ${nparts} ${part} \\
        ${extract_cmd} \\
        --thread-num ${task.cpus} \\
        --out ${prefix} ${extra_args}
    """

    stub:
    nparts = nparts_gcta ?: 1
    part = part_gcta_job ?: 1
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.part_${nparts}_${part}.grm.id
    touch ${prefix}.part_${nparts}_${part}.grm.bin
    touch ${prefix}.part_${nparts}_${part}.grm.N.bin
    """
}
