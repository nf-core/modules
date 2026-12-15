nextflow.enable.types = true

process DDS_CREATEPROJECT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        title: String,
        description: String,
        pi: String,
        token_file: Path
    )

    output:
    record(
        id: id,
        log: file('output.log'),
    )

    script:
    """
    # dds requires 600 permissions on the token file; copy first since Nextflow stages inputs as symlinks
    cp ${token_file} token.conf
    chmod 600 token.conf
    dds --token-path token.conf project create --title "${title}" --description "${description}" --principal-investigator "${pi}" > output.log
    """

    stub:
    """
    touch output.log
    """
}
