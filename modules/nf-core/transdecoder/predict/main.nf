// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRANSDECODER_PREDICT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fold: Path,
        transdecoder_predict_args: String?
    )

    output:
    record(
        id: id,
        pep: file("*.transdecoder.pep"),
        gff3: file("*.transdecoder.gff3"),
        cds: file("*.transdecoder.cds"),
        bed: file("*.transdecoder.bed"),
    )

    script:
    def args = transdecoder_predict_args ?: ''
    """
    # \$fold is staged into TRANSDECODER_LONGORF's own output -- a symlink under local/shared-filesystem
    # staging, but a real copy under stageInMode 'copy' (the default for cloud storage without Fusion).
    # TransDecoder.Predict writes its checkpoints and intermediates there, which mutates that other
    # task's output and makes this task uncacheable across -resume (nf-core/modules#12799). Give it a
    # private, writable directory of symlinks instead. mv handles both staging modes: it moves a
    # symlink as a symlink, and renames a real directory in place, so nothing is deleted either way.
    # find avoids the dotglob/nullglob shell-option juggling that caused three earlier bugs here.
    mv "${fold}" "${fold}.staged"
    real_fold=\$(readlink -f "${fold}.staged")
    [ -d "\$real_fold" ] || { echo "TRANSDECODER_LONGORF's directory is missing: \$real_fold" >&2; exit 1; }
    [ -n "\$(ls -A "\$real_fold")" ] || { echo "TRANSDECODER_LONGORF produced an empty directory: \$real_fold" >&2; exit 1; }
    mkdir "${fold}"
    find "\$real_fold" -mindepth 1 -maxdepth 1 -exec ln -s {} "${fold}"/ \\;

    TransDecoder.Predict \\
        ${args} \\
        -O . \\
        -t \\
        ${fasta}
    """

    stub:
    def fasta_no_gz = "${fasta}".replaceFirst(/\.gz/, '')
    """
    touch ${fasta_no_gz}.transdecoder.pep
    touch ${fasta_no_gz}.transdecoder.gff3
    touch ${fasta_no_gz}.transdecoder.cds
    touch ${fasta_no_gz}.transdecoder.bed
    """
}
