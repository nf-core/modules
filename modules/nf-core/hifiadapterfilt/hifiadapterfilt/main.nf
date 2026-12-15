// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HIFIADAPTERFILT_HIFIADAPTERFILT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        db: Path,
        hifiadapterfilt_hifiadapterfilt_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: file("${prefix}.filt.fastq.gz"),
        stats: file("${prefix}.stats"),
        blastout: file("${prefix}.contaminant.blastout"),
        blocklist: file("${prefix}.blocklist")
    )

    script:
    def args = hifiadapterfilt_hifiadapterfilt_args ?: ''
    def ext  = reads.name.endsWith('.bam') ? '.bam' :
        (reads.name.endsWith('.fastq.gz') || reads.name.endsWith('.fq.gz')) ? '.fastq.gz' : '.fastq'
    prefix   = output_prefix ?: id
    """
    # Workaround: BusyBox sed in this container lacks GNU step-address syntax (1~4,2~4).
    # hifiadapterfilt.sh uses `sed -n '1~4s/^@/>/p;2~4p'` to convert FASTQ→FASTA for
    # BLAST, but BusyBox sed silently produces empty output, preventing adapter detection.
    # An awk-based sed wrapper is placed earlier in PATH to intercept step-address calls;
    # all other sed invocations fall through to /usr/bin/sed.
    mkdir -p _wrappers
    cat > _wrappers/sed << 'SEDWRAP'
#!/bin/sh
case "\$*" in
    *1~4*)
        awk 'NR%4==1{print ">"substr(\$0,2)} NR%4==2{print}'
        ;;
    *)
        /usr/bin/sed "\$@"
        ;;
esac
SEDWRAP
    chmod +x _wrappers/sed

    # Workaround: hifiadapterfilt.sh resolves the BLAST database path by splitting PATH
    # on ':' and grep-ing for "HiFiAdapterFilt/DB". The bioconda package installs the
    # database to /usr/local/bin/DB which never matches that pattern. Create the expected
    # directory structure from the provided db input and inject it into PATH.
    mkdir -p HiFiAdapterFilt
    ln -s \$(realpath ${db}) HiFiAdapterFilt/DB
    export PATH="\$PWD/_wrappers:\$PWD/HiFiAdapterFilt/DB:\$PATH"

    ln -s \$(realpath ${reads}) ${prefix}${ext}

    hifiadapterfilt.sh \\
        -t ${task.cpus} \\
        -o . \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.filt.fastq.gz
    touch ${prefix}.stats
    touch ${prefix}.contaminant.blastout
    touch ${prefix}.blocklist
    """
}
