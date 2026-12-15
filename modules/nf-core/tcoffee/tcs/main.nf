// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TCOFFEE_TCS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        msa: Path,
        lib: Path?,
        score_keys: List<String>,
        score_values: List<String>,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tcs: file("*.tcs"),
        scores: file("*.scores"),
    )

    script:
    def prefix = output_prefix ?: id
    def lib_arg = lib ? "-lib ${lib}" : ""
    def header = score_keys.join(",")
    def values = score_values.join(",")
    def unzipped_name = "${msa}".replaceFirst(/\.gz/, '')
    """
    export TEMP='./'
    filename=${msa}
    if [[ \$(basename ${msa}) == *.gz ]] ; then
        unpigz -f ${msa}
        filename=${unzipped_name}
    fi

    # Bad hack to circumvent t_coffee bug
    # Issue described already in: https://github.com/cbcrg/tcoffee/issues/3
    # Add an A in front of filename if the file begins with A
    first_letter_filename=\${filename:0:1}
    if [ "\$first_letter_filename" == "A" ]; then input="A"\$filename; else input=\$filename;  fi

    t_coffee -infile \$input \
        -evaluate -output=score_ascii \
        ${lib_arg} \
        -outfile ${prefix}.tcs

    # Add metadata info to output file
    echo "${header},TCS" > "${prefix}.scores"

    # Add values
    scores=\$(grep 'SCORE=' ${prefix}.tcs | cut -d '=' -f 2 )
    echo "${values},\$scores" >> "${prefix}.scores"
    """

    stub:
    def prefix = output_prefix ?: id
    """
    # Otherwise, tcoffee will crash when calling its version
    export TEMP='./'
    touch ${prefix}.tcs
    touch ${prefix}.scores
    """
}
