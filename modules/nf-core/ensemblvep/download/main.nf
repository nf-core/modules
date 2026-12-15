// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ENSEMBLVEP_DOWNLOAD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: String,
        species: String,
        cache_version: String,
        preflight_check: Boolean,
        ensemblvep_download_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cache: file(prefix, type: 'dir'),
    )

    script:
    def args = ensemblvep_download_args ?: ''
    prefix = output_prefix ?: 'vep_cache'
    def filename = "${species}_vep_${cache_version}_${assembly}.tar.gz"
    def checksums_url = "https://ftp.ensembl.org/pub/release-${cache_version}/variation/indexed_vep_cache/CHECKSUMS"
    """
    if [ "${preflight_check}" = "true" ]; then
        perl -MHTTP::Tiny -e '
            my \$r = HTTP::Tiny->new(timeout => 30)->get("${checksums_url}");
            \$r->{success} or die "Failed to fetch CHECKSUMS (HTTP \$r->{status})\\n";
            \$r->{content} =~ /\\Q${filename}\\E/ or die "${filename} not found in CHECKSUMS\\n";
            print "Pre-flight OK: ${filename} found in CHECKSUMS\\n";
        '
    fi

    vep_install \\
        --CACHEDIR ${prefix} \\
        --SPECIES ${species} \\
        --ASSEMBLY ${assembly} \\
        --CACHE_VERSION ${cache_version} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: 'vep_cache'
    """
    mkdir ${prefix}
    """
}
