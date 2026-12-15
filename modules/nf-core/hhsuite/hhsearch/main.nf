// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HHSUITE_HHSEARCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        aln: Path,
        hh_db: Path,
        hhsuite_hhsearch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hhr: file("*.hhr"),
    )

    script:
    def args = hhsuite_hhsearch_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = aln.extension == "gz" ? true : false
    def aln_name = is_compressed ? aln.baseName : "${aln}"
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${aln} > ${aln_name}
    fi

    file=\$(find ${hh_db}/ -type f -name '*_cs219.ffdata' | head -n 1)
    base=\$(basename "\$file")
    db_name=\${base%_cs219.ffdata}

    hhsearch \\
        ${args} \\
        -cpu ${task.cpus} \\
        -i ${aln_name} \\
        -d ${hh_db}/\$db_name \\
        -o ${prefix}.hhr
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.hhr
    """
}
