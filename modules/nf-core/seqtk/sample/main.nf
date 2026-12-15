// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQTK_SAMPLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        sample_size: Float,
        seqtk_sample_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*.fastq.gz"),
    )

    script:
    def args = seqtk_sample_args ?: ''
    def prefix = output_prefix ?: id
    def seed = (args ==~ /.*\ -s\ ?[0-9]+.*/) ? '' : ' -s100'
    if (!sample_size) {
        error("SEQTK/SAMPLE must have a sample_size value included")
    }
    """
    printf "%s\\n" ${reads.join(' ')} | while read f;
    do
        out=\$(basename \$f | sed 's/\\.f\\(ast\\)\\?q\\.gz\$/.fastq.gz/')
        seqtk \\
            sample \\
            ${args}${seed} \\
            \$f \\
            ${sample_size} \\
            | gzip --no-name > ${prefix}_\${out}
    done
    """

    stub:
    def prefix = output_prefix ?: id

    """
    printf "%s\\n" ${reads.join(' ')} | while read f;
    do
        out=\$(basename \$f | sed 's/\\.f\\(ast\\)\\?q\\.gz\$/.fastq.gz/')
        echo | gzip --no-name > ${prefix}_\${out}
    done
    """
}
