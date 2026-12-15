// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANGSD_CONTAMINATION {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        icounts: Path,
        hapmap_file: Path,
        angsd_contamination_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = angsd_contamination_args ?: ''
    def prefix = output_prefix ?: id
    def seed_cmd = args.contains("-s ") ? '' : '-s 1'
    """
    contamination \
        ${args} \
        ${seed_cmd} \
        -a ${icounts} \
        -h ${hapmap_file} \
        -p ${task.cpus} \
        2>| >(tee ${prefix}.txt >&2)
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
