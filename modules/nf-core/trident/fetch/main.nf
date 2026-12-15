// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRIDENT_FETCH {
    tag "${fetch_fn?.name ?: ''} ${fetch_s ?: ''}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        archive_dir: List<Path>?,
        fetch_fn: Path?,
        fetch_s: String?,
        trident_fetch_args: String?
    )

    stage:
    stageAs archive_dir, 'archive'

    output:
    // The local archive directory given as input, if any, is emitted as an output to allow for downstream processes to use it. Defaults to "output_archive" if no archive_dir is provided as input.
    record(
        id: id,
        local_archive: file(output_archive_dir, type: 'dir', optional: true, includeInputs: true),
        downloaded_packages: files("output_archive/*", type: 'dir', optional: true),
    )

    script:
    def args = trident_fetch_args ?: ''
    def fetch_string = fetch_s ? "--fetchString ${fetch_s}" : ''
    def fetch_file = fetch_fn ? "--fetchFile ${fetch_fn}" : ''
    // fetch will always download to the first directory provided in `-d`, but check all provided dirs for already downloaded packages.
    // Handle multiple archive directories if provided
    def archives = archive_dir ? '-d ' + archive_dir.join(" -d ") : ''
    output_archive_dir = archive_dir ? "${archive_dir[0]}" : 'output_archive'
    """
    trident fetch\\
        -d output_archive/ \\
        ${archives} \\
        ${args} \\
        ${fetch_string} \\
        ${fetch_file}
    """

    stub:
    def args = trident_fetch_args ?: ''
    def fetch_string = fetch_s ? "--fetchString ${fetch_s}" : ''
    def fetch_file = fetch_fn ? "--fetchFile ${fetch_fn}" : ''
    def archives = archive_dir ? archive_dir.join(" -d ") : ''
    output_archive_dir = archive_dir ? "${archive_dir[0]}" : 'output_archive'
    """
    echo trident fetch ${archives} ${fetch_string} ${fetch_file} ${args}

    mkdir -p output_archive/dummy_package_dir
    touch output_archive/dummy_package_dir/POSEIDON.yml
    touch output_archive/dummy_package_dir/dummy_package.geno
    touch output_archive/dummy_package_dir/dummy_package.snp
    touch output_archive/dummy_package_dir/dummy_package.ind
    touch output_archive/dummy_package_dir/dummy_package.janno
    """
}
