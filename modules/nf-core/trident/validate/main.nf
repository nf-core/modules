nextflow.enable.types = true

process TRIDENT_VALIDATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    // Inputs need to be synchronised so that all files for a given package are provided together.
    record(
        id: String,
        input_package: Path,
        trident_validate_args: String?
    )

    output:
    record(
        id: id,
        validated_packages: tuple(file(input_package.name), env('EXIT_CODE')),
    )

    script:
    def args = trident_validate_args ?: ''
    """
    trident validate \
        -d . \
        ${args} || EXIT_CODE=\$?

    EXIT_CODE=\${EXIT_CODE:-0}
    """

    stub:
    def args = trident_validate_args ?: ''
    """
    EXIT_CODE=0
    echo trident validate -d . ${args}
    """
}
