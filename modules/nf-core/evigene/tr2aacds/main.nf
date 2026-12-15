// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EVIGENE_TR2AACDS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        evigene_tr2aacds_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dropset: file("dropset", type: 'dir'),
        okayset: file("okayset", type: 'dir'),
    )

    script:
    def args = evigene_tr2aacds_args ?: ''
    def prefix = output_prefix ?: id

    def max_memory = 7 * 1024
    if (!task.memory) {
        log.info('[evigene] Available memory not known - defaulting to 7GB. Specify process memory requirements to change this.')
    }
    else {
        max_memory = (task.memory.toMega() * 8).intdiv(10)
    }

    def simple_name = fasta.simpleName
    def rename_files = (simple_name != prefix) ? 'yes' : 'no'
    """
    # Nextflow changes the container --entrypoint to /bin/bash (container default entrypoint: /usr/local/env-execute)
    # Check for container variable initialisation script and source it.
    if [ -f "/usr/local/env-activate.sh" ]; then
        set +u  # Otherwise, errors out because of various unbound variables
        . "/usr/local/env-activate.sh"
        set -u
    fi

    \$EVIGENEHOME/scripts/prot/tr2aacds.pl \\
        ${args} \\
        -NCPU=${task.cpus} \\
        -MAXMEM=${max_memory} \\
        -cdnaseq ${fasta}

    if [ "${rename_files}" = "yes" ]; then
        find \\
            dropset \\
            -type f \\
            -exec sh -c 'mv "\$1" "\$(echo \$1 | sed s/${simple_name}/${prefix}/)"' sh {} \\;

        find \\
            okayset \\
            -type f \\
            -exec sh -c 'mv "\$1" "\$(echo \$1 | sed s/${simple_name}/${prefix}/)"' sh {} \\;
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    def max_memory = 7 * 1024
    if (!task.memory) {
        log.info('[evigene] Available memory not known - defaulting to 7GB. Specify process memory requirements to change this.')
    }
    else {
        max_memory = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    # Nextflow changes the container --entrypoint to /bin/bash (container default entrypoint: /usr/local/env-execute)
    # Check for container variable initialisation script and source it.
    if [ -f "/usr/local/env-activate.sh" ]; then
        set +u  # Otherwise, errors out because of various unbound variables
        . "/usr/local/env-activate.sh"
        set -u
    fi

    mkdir dropset
    touch dropset/${prefix}.drop.aa
    touch dropset/${prefix}.drop.cds
    touch dropset/${prefix}.drop.tr

    mkdir okayset
    touch okayset/${prefix}.ann.txt
    touch okayset/${prefix}.cull.aa
    touch okayset/${prefix}.cull.cds
    touch okayset/${prefix}.cull.mrna
    touch okayset/${prefix}.genesum.txt
    touch okayset/${prefix}.mainalt.tab
    touch okayset/${prefix}.okay.aa
    touch okayset/${prefix}.okay.cds
    touch okayset/${prefix}.okay.mrna
    touch okayset/${prefix}.pubids
    touch okayset/${prefix}.pubids.old
    touch okayset/${prefix}.pubids.realt.log
    """
}
