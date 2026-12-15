// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FALCO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        falco_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: files("*.html"),
        txt: files("*.txt"),
    )

    script:
    def args = falco_args ?: ''
    def prefix = output_prefix ?: id
    if (reads.size() == 1) {
        """
        falco ${args} --threads ${task.cpus} ${reads.join(' ')} -D ${prefix}_fastqc_data.txt -S ${prefix}_summary.txt -R ${prefix}_report.html
        """
    }
    else {
        """
        falco ${args} --threads ${task.cpus} ${reads.join(' ')}
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_data.txt
    touch ${prefix}_fastqc_data.html
    touch ${prefix}_summary.txt
    """
}
