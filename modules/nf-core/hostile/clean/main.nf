// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.


nextflow.enable.types = true

process HOSTILE_CLEAN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: Set<Path>,
        reference_dir: Path,
        reference_name: String,
        hostile_clean_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reads, 'input_reads/*'

    output:
    record(
        id: id,
        fastq: files('*.fastq.gz'),
        json: file('*.json'),
    )

    script:
    def args = hostile_clean_args ?: ''
    def prefix = output_prefix ?: id
    def sorted_reads = single_end ? reads.toList() : reads.toSorted { read -> read.name }
    // Link the reads under the prefix, so that output names and the sample name in the report do not depend on input file names
    def suffix = sorted_reads[0].name.endsWith('.gz') ? 'fastq.gz' : 'fastq'
    def reads_cmd = single_end
        ? "--fastq1 r1/${prefix}.${suffix}"
        : "--fastq1 r1/${prefix}.${suffix} --fastq2 r2/${prefix}.${suffix}"
    def link_r2 = single_end ? '' : "mkdir r2 && ln -s ../${sorted_reads[1]} r2/${prefix}.${suffix}"
    """
    mkdir r1 && ln -s ../${sorted_reads[0]} r1/${prefix}.${suffix}
    ${link_r2}

    ## A directory is used as the Hostile cache; a single index file (e.g. a minimap2 .mmi) is passed by path in reference_name
    if [ -d ${reference_dir} ]; then
        export HOSTILE_CACHE_DIR=${reference_dir}
    else
        export HOSTILE_CACHE_DIR=\$PWD/hostile_cache
    fi

    ## Reorder the reads for reproducibility
    ## Set offline as we never want this process to auto-download reference files as required input channel
    hostile \\
        clean \\
        ${args} \\
        --threads ${task.cpus} \\
        ${reads_cmd} \\
        --index ${reference_name} \\
        --output . \\
        --reorder \\
        --airplane \\
        | tee > ${prefix}.json
    """

    stub:
    def prefix = output_prefix ?: id
    def fake_reads = single_end
        ? "echo '' | gzip > ${prefix}.clean.fastq.gz"
        : "echo '' | gzip > ${prefix}.clean_1.fastq.gz\n    echo '' | gzip > ${prefix}.clean_2.fastq.gz"
    """
    export HOSTILE_CACHE_DIR=${reference_dir}
    ${fake_reads}

    touch ${prefix}.json
    """
}
