// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAILFINDR {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fast5: Path,
        tailfindr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv_gz: file("*.csv.gz"),
    )

    script:
    def args = tailfindr_args ? ", ${tailfindr_args}" : ''
    def prefix = output_prefix ?: id

    """
    R --vanilla --slave -e "library(tailfindr);
    find_tails(fast5_dir = './' ,
    save_dir = './' ${args},
    csv_filename = \'${prefix}.csv\',
    num_cores = ${task.cpus})";
    gzip ${prefix}.csv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.csv.gz
    """
}
