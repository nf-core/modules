nextflow.enable.types = true

process BULLSEYE_PARSEBAM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bullseye_parse_min_coverage: String,
        bullseye_parsebam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        matrix: file("*.matrix.gz"),
    )

    script:
    def args = bullseye_parsebam_args ?: ''
    def prefix = output_prefix ?: id
    """
    perl -S parseBAM.pl \\
        --input ${bam} \\
        --output ${prefix}.matrix \\
        --cpu ${task.cpus} \\
        --minCoverage ${bullseye_parse_min_coverage} \\
        ${args}

    # parseBAM.pl may emit either <prefix>.matrix or <prefix>.matrix.gz depending on mode/version.
    # Tabix-indexing is left to a dedicated downstream step (e.g. htslib/bgziptabix).
    if [[ -s ${prefix}.matrix ]]; then
        bgzip -f ${prefix}.matrix
    elif [[ ! -s ${prefix}.matrix.gz ]]; then
        echo "parseBAM.pl did not produce ${prefix}.matrix or ${prefix}.matrix.gz" >&2
        exit 1
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.matrix.gz
    """
}
