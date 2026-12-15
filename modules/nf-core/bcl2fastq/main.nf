// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCL2FASTQ {
    tag "${lane ? "${id}.${lane}" : id}"
    label 'process_high'

    container "quay.io/nf-core/bcl2fastq:2.20.0.422"

    input:
    record(
        id: String,
        lane: Integer?,
        samplesheet: Path,
        run_dir: Path,
        bcl2fastq_args: String?,
        tar_args: String?,
        tar_args2: String?
    )

    output:
    record(
        id: id,
        fastq: files("output/**_S[1-9]*_R?_00?.fastq.gz"),
        fastq_idx: files("output/**_S[1-9]*_I?_00?.fastq.gz", optional: true),
        undetermined: file("output/**Undetermined_S0*_R?_00?.fastq.gz", optional: true),
        undetermined_idx: file("output/**Undetermined_S0*_I?_00?.fastq.gz", optional: true),
        reports: file("output/Reports"),
        stats: file("output/Stats"),
        interop: files("InterOp/*.bin"),
        xml: files("**/*.xml", includeInputs: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("BCL2FASTQ module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = bcl2fastq_args ?: ''
    def args2 = tar_args ?: ''
    def args3 = tar_args2 ?: ''
    def input_tar = run_dir.name.endsWith(".tar.gz") ? true : false
    def input_dir = input_tar ? run_dir.name.replaceFirst(/\.tar\.gz/, '') : run_dir.name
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

    bcl2fastq \\
        ${args} \\
        --output-dir output \\
        --runfolder-dir ${input_dir} \\
        --sample-sheet ${samplesheet} \\
        --processing-threads ${task.cpus}

    cp -r ${input_dir}/InterOp .
    """

    stub:
    """
    mkdir -p output
    echo "" | gzip > output/Sample1_S1_L001_R1_001.fastq.gz
    echo "" | gzip > output/Undetermined_S0_L001_R1_001.fastq.gz

    mkdir -p InterOp
    echo "fake interop file" > InterOp/IndexMetricsOut.bin
    mkdir -p output/Reports
    echo "fake report" > output/Reports/index.html
    mkdir -p output/Stats
    echo "fake stats" > output/Stats/Stats.json
    echo "fake RunInfo" > output/RunInfo.xml
    """
}
