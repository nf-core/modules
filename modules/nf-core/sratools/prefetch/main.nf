// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SRATOOLS_PREFETCH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sra_id: String,
        ncbi_settings: Path,
        certificate: Path?,
        sratools_prefetch_args: String?,
        retry_args: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/retry_with_backoff.sh", checkIfExists: true), 'retry_with_backoff.sh'

    output:
    record(
        id: id,
        sra: file(sra_id, type: 'dir'),
    )

    script:
    def args = sratools_prefetch_args ?: ''
    def args2 = retry_args ?: '5 1 100' // <num retries> <base delay in seconds> <max delay in seconds>
    def certificate_name = certificate?.name ?: ''
    def cert_arg = certificate
        ? (certificate_name.endsWith('.jwt')
            ? "--perm ${certificate}"
            : certificate_name.endsWith('.ngc') ? "--ngc ${certificate}" : '')
        : ''
    def final_args = "${args} ${cert_arg}".trim()

    """
    ./retry_with_backoff.sh '${ncbi_settings.name}' '${args2}' '${final_args}' '${sra_id}'
    """

    stub:
    """
    mkdir ${sra_id}
    touch ${sra_id}/${sra_id}.sra
    """
}
