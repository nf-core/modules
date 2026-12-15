// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_TABULARTOGSEACLS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samples: Path,
        separator: String?,
        variable: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cls: file("*.cls"),
    )

    script:
    def prefix = output_prefix ?: id
    def sep = separator ? separator : (samples.name.endsWith(".tsv") ? '\t' : ',')
    sep = sep == '\t' ? '\\t' : sep
    if (!variable) {
        error("Supply a variable in the sample sheet from which to derive classes")
    }
    """
    cls_file=${prefix}.cls

    column_number=\$(cat ${samples} | head -n 1 | tr '${sep}' "\\n" | grep -En "^${variable}\$" | awk -F':' '{print \$1}')
    classes=\$(tail -n +2 ${samples} | awk -F'${sep}' '{print \$'\$column_number'}' | sed 's/^\$/empty/g')
    unique_classes=\$(echo -e "\$classes" | awk '!x[\$0]++')

    echo -e "\$(echo -e \"\$classes\" | wc -l) \$(echo -e \"\$unique_classes\" | wc -l) 1" > \$cls_file
    echo -e "#\$(echo -e \"\$unique_classes\" | tr '\\n' ' ')" | sed "s/ \$//" >> \$cls_file
    echo -e "\$classes" | tr '\\n' ' ' | sed "s/ \$//" >> \$cls_file
    echo -e "\\n" >> \$cls_file
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.cls
    """
}
