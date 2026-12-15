// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MTMALIGN_ALIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pdbs: List<Path>,
        compress: Boolean,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("${prefix}.aln${compress ? '.gz' : ''}"),
        structure: file("${prefix}.pdb${compress ? '.gz' : ''}"),
    )

    script:
    prefix = output_prefix ?: id
    // mTMalign is not capable of writing to stdout
    // if -o /dev/stdout is specified, the output file will be polluted with debug messages emitted by mTMalign
    """
    # decompress input files if required
    if ls ./*.pdb.gz 2&> /dev/null; then # check if any files are compressed; calling unpigz with an empty arg will cause it to panic
        unpigz -d ./*.pdb.gz
    fi

    # construct input file for mtmalign
    ls *.pdb | sed s/\\ /\\n/ > input_list.txt

    mtm-align -i input_list.txt -o ${prefix}.pdb
    # -o does not affect the fasta naming, so move it to the new name
    mv ./mTM_result/result.fasta ${prefix}.aln
    mv ./mTM_result/${prefix}.pdb ${prefix}.pdb
    # Remove ".pdb" from the ids in the alignment file
    sed -i 's/\\.pdb//g' ${prefix}.aln

    # compress both output files
    if ${compress}; then
        pigz -p ${task.cpus} ${prefix}.aln ${prefix}.pdb
    fi
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.aln${compress ? '.gz' : ''}
    touch ${prefix}.pdb${compress ? '.gz' : ''}
    """
}
