// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UNTAR {
    tag "${archive}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        archive: Path,
        untar_args: String?,
        untar_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        untar: file(prefix),
    )

    script:
    def args = untar_args ?: ''
    def args2 = untar_args2 ?: ''
    prefix = output_prefix ?: (id ?: archive.baseName.replaceFirst(/\.tar$/, ""))

    """
    mkdir ${prefix}

    ## Ensures --strip-components only applied when top level of tar contents is a directory
    ## If just files or multiple directories, place all in prefix
    if [[ \$(tar -taf ${archive} | grep -o -P "^.*?\\/" | uniq | wc -l) -eq 1 ]]; then
        tar \\
            -C ${prefix} --strip-components 1 \\
            -xavf \\
            ${args} \\
            ${archive} \\
            ${args2}
    else
        tar \\
            -C ${prefix} \\
            -xavf \\
            ${args} \\
            ${archive} \\
            ${args2}
    fi

    """

    stub:
    prefix = output_prefix ?: (id ?: "${archive}".replaceFirst(/\.[^\.]+(.gz)?$/, ""))
    """
    mkdir ${prefix}
    ## Dry-run untaring the archive to get the files and place all in prefix
    if [[ \$(tar -taf ${archive} | grep -o -P "^.*?\\/" | uniq | wc -l) -eq 1 ]]; then
        for i in `tar -tf ${archive}`;
        do
            if [[ \$(echo "\${i}" | grep -E "/\$") == "" ]];
            then
                touch \${i}
            else
                mkdir -p \${i}
            fi
        done
    else
        for i in `tar -tf ${archive}`;
        do
            if [[ \$(echo "\${i}" | grep -E "/\$") == "" ]];
            then
                touch ${prefix}/\${i}
            else
                mkdir -p ${prefix}/\${i}
            fi
        done
    fi
    """
}
