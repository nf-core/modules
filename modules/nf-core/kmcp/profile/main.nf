// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KMCP_PROFILE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        search_results: Path,
        db: Path,
        level: String,
        kmcp_profile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        profile: file("*.profile"),
    )

    script:
    def args = kmcp_profile_args ?: ''
    def prefix = output_prefix ?: id
    def taxid = level == 'species' ? "-T \$(find -L . -name '*map' -type f)" : ""
    def taxdmp = level == 'species' ? "-X \$(find -L . -name 'nodes.dmp' -type f | sed 's#nodes.dmp\$##g')" : ""
    if (!['species', 'strain', 'assembly'].contains(level)) {
        error("[KMCP_PROFILE] ERROR: --level must be one of 'species', 'strain' or 'assembly'")
    }
    """
    ## Input validation checks, as require files come via a directory in an input channel (can't come through separate files)
    if [[ "${level}" == "species" && \$(find -L . -name '*map' -type f) == "" ]]; then
        echo "[KMCP_PROFILE] ERROR: --level 'species' requires a reference to taxid map file to be provided in the database directory. These files are not detected."
    fi

    if [[ "${level}" == "species" && \$(find -L . -name 'nodes.dmp' -type f | sed 's#nodes.dmp\$##g') == "" ]]; then
        echo "[KMCP_PROFILE] ERROR: --level 'species' requires taxdump files to be provided in the database directory. These files are not detected."
    fi

    kmcp \\
        profile \\
        --level ${level} \\
        -j ${task.cpus} \\
        -o ${prefix}.profile \\
        ${args} \\
        ${taxdmp} \\
        ${taxid} \\
        ${search_results}
    """

    stub:
    def prefix = output_prefix ?: id
    if (!['species', 'strain', 'assembly'].contains(level)) {
        error("[KMCP_PROFILE] ERROR: --level must be one of 'species', 'strain' or 'assembly'")
    }
    """
    touch ${prefix}.profile
    """
}
