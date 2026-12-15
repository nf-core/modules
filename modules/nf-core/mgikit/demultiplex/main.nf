// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MGIKIT_DEMULTIPLEX {
    tag "${lane ? "${id}-${lane}" : id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        lane: Integer?,
        samplesheet: Path,
        run_dir: Path,
        mgikit_demultiplex_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("${prefix}/*.fastq.gz"),
        undetermined: files("${prefix}_undetermined/*.fastq.gz", optional: true),
        ambiguous: files("${prefix}_ambiguous/*.fastq.gz", optional: true),
        undetermined_reports: files("${prefix}/*mgikit.undetermined_barcode*", optional: true),
        ambiguous_reports: files("${prefix}/*mgikit.ambiguous_barcode*", optional: true),
        general_info_reports: file("${prefix}/*mgikit.general"),
        index_reports: file("${prefix}/*mgikit.info"),
        sample_stat_reports: file("${prefix}/*mgikit.sample_stats"),
        qc_reports: files("${prefix}/*mgikit.{info,general,ambiguous_barcode,undetermined_barcode}"),
    )

    script:
    def args = mgikit_demultiplex_args ?: ''
    def run_id = lane ? "${id}-${lane}" : id
    prefix = output_prefix ?: "out-${run_id}"

    """
    mgikit demultiplex \\
        -i "${run_dir}" \\
        -s "${samplesheet}" \\
        -o "${prefix}" \\
        ${args}

    if find ${prefix} -name 'Undetermined*.fastq.gz' -print -quit | grep -q .; then
        mkdir -p "${prefix}_undetermined"
        mv ${prefix}/Undetermined*.fastq.gz ${prefix}_undetermined/
    fi

    if find ${prefix} -name 'Ambiguous*.fastq.gz' -print -quit | grep -q .; then
        mkdir -p "${prefix}_ambiguous"
        mv ${prefix}/Ambiguous*.fastq.gz ${prefix}_ambiguous/
    fi

    """

    stub:
    def run_id = lane ? "${id}-${lane}" : id
    prefix = output_prefix ?: "out-${run_id}"
    """
    mkdir "${prefix}"
    mkdir -p "${prefix}_undetermined"

    touch "${prefix}/FC1.L01.mgikit.general"
    touch "${prefix}/FC1.L01.mgikit.info"
    touch "${prefix}/FC1.L01.mgikit.undetermined_barcode"
    touch "${prefix}/FC1.L01.mgikit.sample_stats"

    echo "@R001:0001:FC1:1:60:1:3 1:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}/23-001_S1_L01_R1_001.fastq.gz"
    echo "@R001:0001:FC1:1:60:1:3 2:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}/23-001_S1_L01_R2_001.fastq.gz"
    echo "@R001:0001:FC1:1:60:1:3 1:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}/23-002_S2_L01_R1_001.fastq.gz"
    echo "@R001:0001:FC1:1:60:1:3 2:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}/23-002_S2_L01_R2_001.fastq.gz"

    echo "@R001:0001:FC1:1:60:1:3 1:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}_undetermined/Undetermined_L01_R1_001.fastq.gz"
    echo "@R001:0001:FC1:1:60:1:3 2:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}_undetermined/Undetermined_L01_R2_001.fastq.gz"
    """
}
