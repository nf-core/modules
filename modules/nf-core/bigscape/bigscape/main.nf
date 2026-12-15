// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIGSCAPE_BIGSCAPE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gbk_dir: Path,
        pfam_hmm: Path,
        bigscape_bigscape_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file(prefix, type: 'dir'),
    )

    script:
    def args = bigscape_bigscape_args ?: ''
    prefix = output_prefix ?: id
    def pfam_file = pfam_hmm.name.endsWith('.gz') ? pfam_hmm.baseName : "${pfam_hmm}"
    """
    if [[ "${pfam_hmm}" == *.gz ]]; then
        python -c "import gzip, shutil; shutil.copyfileobj(gzip.open('${pfam_hmm}', 'rb'), open('${pfam_file}', 'wb'))"
    fi

    bigscape cluster \\
        --gbk-dir ${gbk_dir} \\
        --pfam-path ${pfam_file} \\
        --output-dir ${prefix} \\
        --cores ${task.cpus} \\
        ${args}

    if [[ "${pfam_hmm}" == *.gz ]]; then
        rm -f ${pfam_file}
    fi
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/network_files
    touch ${prefix}/network_files/mix.network
    mkdir -p ${prefix}/html_content
    touch ${prefix}/html_content/index.html
    """
}
