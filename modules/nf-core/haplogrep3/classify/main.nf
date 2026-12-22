// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process HAPLOGREP3_CLASSIFY {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cf/cf91b1cb6cdfde590a7855fe526eb7649bf2651dee8c58b0da44a19c5a5e2c0f/data'
        : 'community.wave.seqera.io/library/haplogrep3:3.2.2--586b5c87333e0e5f'}"

    input:
    tuple val(meta), path(inputfile)

    output:
    tuple val(meta)             , path("*.txt")                                                                           , emit: txt
    tuple val("${task.process}"), val('haplogrep3'), eval("haplogrep3 | sed -n 's/.*Haplogrep 3 \\([0-9.]\\+\\).*/\\1/p'"), emit: versions_haplogrep3, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def tree_match = args =~ /--tree[= ]+(\S+)/
    def tree = tree_match.find() ? tree_match.group(1) : ''
    if (!tree) {
        error("HAPLOGREP3_CLASSIFY: set the phylotree with '--tree <name>@<version>' in ext.args, e.g. '--tree phylotree-rsrs@17.1'")
    }
    def (tree_name, tree_version) = tree.tokenize('@')
    """
    # Haplogrep3 reads its trees from the directory holding haplogrep3.jar. Bioconda installs
    # them there in a post-link script, which container builds may not run, and the image can be
    # read-only. Use a writable copy and download the tree only if it is not already installed.
    HAPLOGREP3_DIR=\$(dirname \$(readlink -f \$(which haplogrep3)))
    mkdir -p haplogrep3_home
    cp \$HAPLOGREP3_DIR/haplogrep3 haplogrep3_home/haplogrep3
    cp \$HAPLOGREP3_DIR/haplogrep3.jar haplogrep3_home/haplogrep3.jar
    cp \$HAPLOGREP3_DIR/haplogrep3.yaml haplogrep3_home/haplogrep3.yaml
    if [ -d \$HAPLOGREP3_DIR/trees ]; then
        cp -r \$HAPLOGREP3_DIR/trees haplogrep3_home/trees
    fi
    if [ ! -d haplogrep3_home/trees/${tree_name}/${tree_version} ]; then
        haplogrep3_home/haplogrep3 install-tree ${tree}
    fi

    haplogrep3_home/haplogrep3 \\
        classify \\
        $args \\
        --in $inputfile \\
        --out ${prefix}.txt
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.txt
    """

}
