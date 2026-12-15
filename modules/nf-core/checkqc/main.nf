// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHECKQC {
    tag id
    label 'process_single'

    container 'community.wave.seqera.io/library/sample-sheet_click_numpy_pandas_pruned:112535348dbb3453'

    input:
    record(
        id: String,
        run_dir: Path,
        checkqc_config: Path?,
        checkqc_args: String?,
        tar_args: String?,
        tar_args2: String?
    )

    output:
    record(
        id: id,
        report: file("*checkqc_report.json"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CheckQC module does not support Conda yet. Please use Docker / Singularity / Podman instead.")
    }

    def args = checkqc_args ?: ''
    def args2 = tar_args ?: ''
    def args3 = tar_args2 ?: ''
    def config = checkqc_config ? "--config ${checkqc_config}" : ''
    def input_tar = run_dir.name.endsWith(".tar.gz") ? true : false
    def input_dir = input_tar ? run_dir.name.replaceFirst(/\.tar\.gz/, '') : "${run_dir}"

    """
    if [ ! -d ${input_dir} ]; then
        mkdir -p ${input_dir}
    fi

    if ${input_tar}; then
        ## Ensures --strip-components only applied when top level of tar contents is a directory
        ## If just files or multiple directories, place all in ${input_dir}

        if [[ \$(tar -taf ${run_dir} | grep -o -P "^.*?\\/" | uniq | wc -l) -eq 1 ]]; then
            tar \\
                -C ${input_dir} --strip-components 1 \\
                -xavf \\
                ${args2} \\
                ${run_dir} \\
                ${args3}
        else
            tar \\
                -C ${input_dir} \\
                -xavf \\
                ${args2} \\
                ${run_dir} \\
                ${args3}
        fi
    fi

    checkqc \
        ${args} \
        ${config} \
        --json \
        ${input_dir} > checkqc_report.json || true

    # Check if the output JSON file is empty
    if [[ ! -s checkqc_report.json ]] ; then
        echo "Error: Empty JSON files. Most likely due to missing files in run directory. See .command.log file for errors."
        exit 1
    fi
    """

    stub:
    """
    touch checkqc_report.json
    """
}
