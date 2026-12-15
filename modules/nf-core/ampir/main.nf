// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMPIR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        faa: Path,
        model: String,
        min_length: String,
        min_probability: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        amps_faa: file("*.faa"),
        amps_tsv: file("*.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    if ("${faa}" == "${prefix}.faa") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    Rscript - <<'EOF'
    library(ampir)

    input_seqs <- read_faa('${faa}')
    prediction <- predict_amps(input_seqs,${min_length},model = '${model}')
    prediction <- prediction[which(prediction\$prob_AMP >= as.numeric(${min_probability})), ]
    output_seqs <- input_seqs[row.names(prediction), ]
    write.table(prediction, file = "${prefix}.tsv", row.names = FALSE, sep = "\t", quote = FALSE, dec = '.')
    df_to_faa(output_seqs, "${prefix}.faa")
    EOF
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${faa}" == "${prefix}.faa") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    Rscript - <<'EOF'
    library(ampir)

    t <- file("${prefix}.tsv", "w")
    close(t)

    a <- file("${prefix}.faa", "w")
    close(a)
    EOF
    """
}
