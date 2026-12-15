// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SYNCON_FETCH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequences: Path,
        decon_txt: Path,
        syncon_fetch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        decontaminated_fasta: file("*.fa"),
    )

    script:
    def args = syncon_fetch_args ?: ''
    def prefix = output_prefix ?: id
    if (sequences.getName() == "${prefix}.fa") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    awk 'NR > 1 && \$7 == "<KEEP>" { print \$1 }' ${decon_txt} > keep.decon.txt

    if [ ! -s keep.decon.txt ]; then
        echo "No sequences to keep after decontamination. Creating empty fasta file."
        touch ${prefix}.fa
    else
        syncon fetch \\
            ${args} \\
            -i keep.decon.txt \\
            -o ${prefix}.fa \\
            ${sequences}
    fi

    rm keep.decon.txt
    """

    stub:
    def args = syncon_fetch_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.fa
    """
}
