// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCLCONVERT {
    tag "${lane ? "${id}.${lane}" : id}"
    label 'process_high'

    container "quay.io/nf-core/bclconvert:4.6.2"

    input:
    record(
        id: String,
        lane: Integer?,
        samplesheet: Path,
        run_dir: Path,
        bclconvert_args: String?,
        tar_args: String?,
        tar_args2: String?
    )

    output:
    record(
        id: id,
        fastq: files("output/**_S[1-9]*_R?_00?.fastq.gz", optional: true),
        fastq_idx: files("output/**_S[1-9]*_I?_00?.fastq.gz", optional: true),
        undetermined: file("output/**Undetermined_S0*_R?_00?.fastq.gz", optional: true),
        undetermined_idx: file("output/**Undetermined_S0*_I?_00?.fastq.gz", optional: true),
        reports: file("output/Reports"),
        logs: file("output/Logs"),
        interop: files("output/InterOp/*.bin", optional: true),
        autodetect_samplesheet: file("output/Reports/SampleSheet.autodetect.csv", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("BCLCONVERT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = bclconvert_args ?: ''
    def args2 = tar_args ?: ''
    def args3 = tar_args2 ?: ''
    def input_tar = run_dir.name.endsWith(".tar.gz") ? true : false
    def input_dir = input_tar ? run_dir.name.replaceFirst(/\.tar\.gz/, '') : run_dir.name
    def autodetect = args.contains('demux-autodetect')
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

    bcl-convert \\
        ${args} \\
        --output-directory output \\
        --bcl-input-directory ${input_dir} \\
        --sample-sheet ${samplesheet}

    # fastq is optional only for autodetect mode, which writes no FASTQ files
    if ! ${autodetect} && [ -z "\$(find output -name '*_S[1-9]*_R?_00?.fastq.gz' -print -quit)" ]; then
        echo "ERROR: bcl-convert produced no sample FASTQ files" >&2
        exit 1
    fi

    # copy the InterOp folder contents to ensure it gets picked up when using fusion
    mkdir -p output/InterOp/
    cp -n **/InterOp/*.bin output/InterOp/
    """

    stub:
    def args = bclconvert_args ?: ''
    def autodetect = args.contains('demux-autodetect')
    """
    mkdir -p output/Reports
    if ${autodetect}; then
        echo "fake report file" > output/Reports/SampleSheet.autodetect.csv
    else
        echo "" | gzip > output/Sample1_S1_L001_R1_001.fastq.gz
        echo "" | gzip > output/Undetermined_S0_L001_R1_001.fastq.gz
    fi

    echo "fake report file" > output/Reports/Adapter_Cycle_Metrics.csv
    echo "fake report file" > output/Reports/Adapter_Metrics.csv
    echo "fake report file" > output/Reports/Demultiplex_Stats.csv
    echo "fake report file" > output/Reports/Demultiplex_Tile_Stats.csv
    echo "fake report file" > output/Reports/fastq_list.csv
    echo "fake report file" > output/Reports/Index_Hopping_Counts.csv
    echo "fake report file" > output/Reports/IndexMetricsOut.bin
    echo "fake report file" > output/Reports/Quality_Metrics.csv
    echo "fake report file" > output/Reports/Quality_Tile_Metrics.csv
    echo "fake report file" > output/Reports/RunInfo.xml
    echo "fake report file" > output/Reports/SampleSheet.csv
    echo "fake report file" > output/Reports/Top_Unknown_Barcodes.csv

    mkdir -p output/Logs
    echo "fake log file" > output/Logs/Errors.log
    echo "fake log file" > output/Logs/FastqComplete.log
    echo "fake log file" > output/Logs/Info.log
    echo "fake log file" > output/Logs/Warnings.log

    mkdir -p output/InterOp
    echo "fake InterOp file" > output/InterOp/ControlMetricsOut.bin
    echo "fake InterOp file" > output/InterOp/CorrectedIntMetricsOut.bin
    echo "fake InterOp file" > output/InterOp/ErrorMetricsOut.bin
    echo "fake InterOp file" > output/InterOp/ExtractionMetricsOut.bin
    echo "fake InterOp file" > output/InterOp/IndexMetricsOut.bin
    echo "fake InterOp file" > output/InterOp/QMetricsOut.bin
    echo "fake InterOp file" > output/InterOp/TileMetricsOut.bin
    """
}
