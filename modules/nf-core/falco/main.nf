// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FALCO {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e5/e5b7203d618cd5de398b148b11af63669dfdc55c572c105b306e836c6e37be3e/data'
        : 'community.wave.seqera.io/library/falco:2.0.4--fac9a32791ba4dc6'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.html"), emit: html, optional: true
    tuple val(meta), path("*.txt"), emit: txt, optional: true
    tuple val("${task.process}"), val('falco'), eval("falco --version | sed '1!d;s/.* //'"), topic: versions, emit: versions_falco

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def files = reads instanceof Path ? [reads] : reads
    // falco writes the input's file name into fastqc_data.txt, and MultiQC takes the sample name
    // from there, so the inputs are linked as <prefix> or <prefix>_1 and <prefix>_2.
    def mates = files.withIndex().collect { read, i ->
        def name = files.size() == 1 ? prefix : "${prefix}_${i + 1}"
        [read: read, name: name, input: "falco_in/${name}.${read.name.endsWith('.gz') ? 'fastq.gz' : read.extension}"]
    }
    def links = mates.collect { mate -> "ln -s \"\$(readlink -f '${mate.read}')\" '${mate.input}'" }
    // One single-threaded falco per mate, run concurrently: with falco 2.x --threads > 1
    // the "Per tile sequence quality" values change from run to run on the same reads.
    def runs = mates.collectMany { mate -> ["run_falco '${mate.name}' '${mate.input}' &", 'pids="$pids $!"'] }
    """
    run_falco() {
        # falco 2.x fails on a compressed file without reads
        if [ -z "\$(gzip -cdf "\$2" | head -c 1)" ]; then
            echo "WARNING: no reads in \$2, no falco report written" >&2
            return 0
        fi
        falco ${args} --threads 1 --output "falco_out_\$1" "\$2"
        mv "falco_out_\$1"/*/fastqc_data.txt "\$1_fastqc_data.txt"
        mv "falco_out_\$1"/*/summary.txt "\$1_summary.txt"
        mv "falco_out_\$1"/*/fastqc_report.html "\$1_report.html"
    }

    mkdir -p falco_in
    ${links.join('\n    ')}

    pids=''
    ${runs.join('\n    ')}
    for pid in \$pids; do
        wait "\$pid"
    done
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def names = reads instanceof Path || reads.size() == 1 ? [prefix] : reads.withIndex().collect { _read, i -> "${prefix}_${i + 1}" }
    """
    for name in ${names.collect { name -> "'${name}'" }.join(' ')}; do
        touch "\${name}_fastqc_data.txt"
        touch "\${name}_summary.txt"
        touch "\${name}_report.html"
    done
    """
}
