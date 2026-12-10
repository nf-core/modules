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
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.txt"), emit: txt
    tuple val("${task.process}"), val('falco'), eval("falco --version | sed '1!d;s/.* //'"), topic: versions, emit: versions_falco

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def files = reads.toList()
    // Paired-end mates are linked as <prefix>_1/_2 because falco writes the input's file
    // name into fastqc_data.txt, and MultiQC takes the sample name from there.
    def mates = files.size() == 1
        ? [[input: "${files[0]}", name: prefix]]
        : files.withIndex().collect { read, i ->
            [input: "falco_in/${prefix}_${i + 1}${read.name.endsWith('.gz') ? '.fastq.gz' : '.fastq'}", name: "${prefix}_${i + 1}", read: read]
        }
    def links = mates.findAll { mate -> mate.read != null }.collect { mate -> "ln -s \"\$(readlink -f '${mate.read}')\" '${mate.input}'" }
    // One single-threaded falco per mate, run concurrently: with falco 2.x --threads > 1
    // the "Per tile sequence quality" values change from run to run on the same reads.
    def runs = mates.withIndex().collectMany { mate, i ->
        ["falco ${args} --threads 1 --output falco_out_${i} '${mate.input}' &", 'pids="$pids $!"']
    }
    def renames = mates.withIndex().collectMany { mate, i ->
        [
            "mv falco_out_${i}/*/fastqc_data.txt '${mate.name}_fastqc_data.txt'",
            "mv falco_out_${i}/*/summary.txt '${mate.name}_summary.txt'",
            "mv falco_out_${i}/*/fastqc_report.html '${mate.name}_report.html'",
        ]
    }
    """
    mkdir -p falco_in
    ${links.join('\n    ')}

    pids=''
    ${runs.join('\n    ')}
    for pid in \$pids; do
        wait "\$pid"
    done

    ${renames.join('\n    ')}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def names = reads.toList().size() == 1 ? [prefix] : reads.toList().withIndex().collect { _read, i -> "${prefix}_${i + 1}" }
    """
    for name in ${names.collect { name -> "'${name}'" }.join(' ')}; do
        touch "\${name}_fastqc_data.txt"
        touch "\${name}_summary.txt"
        touch "\${name}_report.html"
    done
    """
}
