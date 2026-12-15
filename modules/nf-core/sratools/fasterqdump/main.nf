// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SRATOOLS_FASTERQDUMP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        sra: Path,
        ncbi_settings: Path,
        certificate: Path?,
        sratools_fasterqdump_args: String?,
        pigz_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files('*.fastq.gz'),
    )

    script:
    def args = sratools_fasterqdump_args ?: ''
    def args2 = pigz_args ?: ''
    def prefix = output_prefix ?: id
    def outfile = "${prefix}.fastq"
    def exclude_third = single_end ? '' : "mv ${outfile} ${prefix} || echo 'No third file'"
    // Excludes the "${prefix}.fastq" file from output `reads` channel for paired end cases and
    // avoids the '.' in the path bug: https://github.com/ncbi/sra-tools/issues/865
    def certificate_name = certificate?.name ?: ''
    def key_file = ''
    if (certificate_name.endsWith('.jwt')) {
        key_file += " --perm ${certificate}"
    }
    else if (certificate_name.endsWith('.ngc')) {
        key_file += " --ngc ${certificate}"
    }
    """
    export NCBI_SETTINGS="\$PWD/${ncbi_settings}"

    fasterq-dump \\
        ${args} \\
        --threads ${task.cpus} \\
        --outfile ${outfile} \\
        ${key_file} \\
        ./${sra}

    ${exclude_third}

    pigz \\
        ${args2} \\
        --no-name \\
        --processes ${task.cpus} \\
        *.fastq
    """

    stub:
    def args = sratools_fasterqdump_args ?: ''
    def args2 = pigz_args ?: ''
    def prefix = output_prefix ?: id
    def outfile = "${prefix}.fastq"
    def exclude_third = single_end ? '' : "mv ${outfile} ${prefix} || echo 'No third file'"
    // Excludes the "${prefix}.fastq" file from output `reads` channel for paired end cases and
    // avoids the '.' in the path bug: https://github.com/ncbi/sra-tools/issues/865
    def certificate_name = certificate?.name ?: ''
    def key_file = ''
    if (certificate_name.endsWith('.jwt')) {
        key_file += " --perm ${certificate}"
    }
    else if (certificate_name.endsWith('.ngc')) {
        key_file += " --ngc ${certificate}"
    }
    def touch_outfiles = single_end ? "${prefix}.fastq" : "${prefix}_1.fastq ${prefix}_2.fastq"
    """
    touch ${touch_outfiles}

    export NCBI_SETTINGS="\$PWD/${ncbi_settings}"

    echo \\
    "fasterq-dump \\
        ${args} \\
        --threads ${task.cpus} \\
        --outfile ${outfile} \\
        ${key_file} \\
        ./${sra}"

    ${exclude_third}

    pigz \\
        ${args2} \\
        --no-name \\
        --processes ${task.cpus} \\
        *.fastq
    """
}
