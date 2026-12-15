// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TIARA_TIARA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        tiara_tiara_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        classifications: file("${prefix}.{txt,txt.gz}"),
        log: file("log_*.{txt,txt.gz}"),
        fasta: files("*.{fasta,fasta.gz}", optional: true),
    )

    script:
    def args = tiara_tiara_args ?: ''
    prefix = output_prefix ?: id
    """
    tiara -i ${fasta} \
        -o ${prefix}.txt \
        --threads ${task.cpus} \
        ${args}

    ## fix gzip flag weirdness and ensure consistent .fasta filename output
    ## check if fasta files are being output
    if echo "${args}" | grep -qE "tf|to-fasta"; then
        ## check if we've asked for gzip output, then rename files consistently
        if echo "${args}" | grep -q "gz"; then
            find . -name "*_${fasta}*" -exec sh -c 'file=`basename {}`; mv "\$file" "\${file%%_*}_${prefix}.fasta.gz"' \\;
        else
            find . -name "*_${fasta}*" -exec sh -c 'file=`basename {}`; mv "\$file" "\${file%%_*}_${prefix}.fasta"' \\;
        fi
    fi
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    touch log_${prefix}.txt
    touch bacteria_${prefix}.fasta
    """
}
