// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAT2JSON {
    tag "${id} - ${matfile.baseName}"
    label 'process_single'

    container 'quay.io/nf-core/mat2json:1.0.0'

    input:
    record(
        id: String,
        matfile: Path,
        process: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        converted_file: files("${process}/*/*.*"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    mkdir -p ${process}/${prefix}

    results_dir=${process}/${prefix}

    # conversion
    mat2json ${matfile}

    mv -f *.json \$results_dir 2>/dev/null || true
    mv -f *.csv \$results_dir 2>/dev/null || true
    """

    stub:
    def prefix = output_prefix ?: id

    """
    mkdir -p ${process}/${prefix}

    results_dir=${process}/${prefix}

    touch \$results_dir/${prefix}.json
    """
}
