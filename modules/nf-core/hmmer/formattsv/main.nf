// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_FORMATTSV {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    // 'tblout' or 'domtblout' -- selects which HMMER column layout to parse
    record(
        id: String,
        labels: List<String>,
        files: List<Path>,
        format: String,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/format_tblout.sh", checkIfExists: true), 'format_tblout.sh'
    stageAs file("${moduleDir}/scripts/format_domtblout.sh", checkIfExists: true), 'format_domtblout.sh'

    output:
    record(
        id: id,
        tsv: file("*.tsv.gz"),
    )

    script:
    def prefix = output_prefix ?: id
    assert labels.size() == files.size() : "HMMER_FORMATTSV: labels and files must be the same length (got ${labels.size()} labels, ${files.size()} files)"
    assert format in ['tblout', 'domtblout'] : "HMMER_FORMATTSV: format must be 'tblout' or 'domtblout', got '${format}'"
    // Labels/files are quoted per element so a space in a label or path can't misalign them.
    def label_args = labels.collect { l -> "'" + l.replace("'", "'\\''") + "'" }.join(' ')
    def file_args = files.collect { f -> "'" + f.name.replace("'", "'\\''") + "'" }.join(' ')
    if (format == 'tblout') {
        """
        ./format_tblout.sh '${prefix}' ${labels.size()} ${label_args} ${file_args}
        """
    }
    else {
        """
        ./format_domtblout.sh '${prefix}' ${labels.size()} ${label_args} ${file_args}
        """
    }

    stub:
    def prefix = output_prefix ?: id
    assert format in ['tblout', 'domtblout'] : "HMMER_FORMATTSV: format must be 'tblout' or 'domtblout', got '${format}'"
    """
    echo "" | gzip > ${prefix}.${format}.tsv.gz
    """
}
