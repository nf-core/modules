// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QCAT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        barcode_kit: String
    )

    output:
    record(
        id: id,
        reads: files("fastq/*.fastq.gz"),
    )

    script:
    """
    ## Unzip fastq file
    ## qcat doesn't support zipped files yet
    FILE=${reads}
    if [[ \$FILE == *.gz ]]
    then
        zcat ${reads} > unzipped.fastq
        FILE=unzipped.fastq
    fi

    qcat \\
        -f \$FILE \\
        -b ./fastq \\
        --kit ${barcode_kit}

    ## Zip fastq files
    gzip fastq/*
    """

    stub:
    """
    mkdir -p fastq

    echo "" | gzip > fastq/barcode00.fastq.gz
    echo "" | gzip > fastq/none.fastq.gz
    """
}
