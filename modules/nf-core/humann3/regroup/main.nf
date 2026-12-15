// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HUMANN3_REGROUP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        utility_db: Path,
        groups: String,
        humann3_regroup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        regroup: file("*_regroup.tsv.gz"),
    )

    script:
    def args = humann3_regroup_args ?: ''
    def prefix = output_prefix ?: id
    """
    if [[ ${input} == *.gz ]]; then
        gunzip -c ${input} > input.tsv
    else
        cp ${input} input.tsv
    fi

    printf '%s\n' \\
        'import os, sys' \\
        'import humann.config as config' \\
        'config.utility_mapping_database = os.environ["HUMANN_UTILITY_DB"]' \\
        'from humann.tools.regroup_table import main' \\
        'sys.exit(main())' \\
        > run_regroup.py

    export HUMANN_UTILITY_DB="${utility_db}"

    python run_regroup.py \\
        --input input.tsv \\
        --output ${prefix}_regroup.tsv \\
        --groups ${groups} \\
        ${args}

    gzip -n ${prefix}_regroup.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_regroup.tsv.gz
    """
}
