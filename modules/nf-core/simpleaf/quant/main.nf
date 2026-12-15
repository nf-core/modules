// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SIMPLEAF_QUANT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    //
    // Input reads are expected to come as: [ pair1_read1, pair1_read2, pair2_read1, pair2_read2 ]
    // Input array for a sample is created in the same order reads appear in samplesheet as pairs from replicates are appended to array.
    //
    record(
        id: String,
        chemistry: String?,
        reads: List<Path>,
        index: Path?,
        txp2gene: Path?,
        cell_filter: String,
        number_cb: Integer?,
        cb_list: Path?,
        resolution: String,
        map_dir: Path?,
        simpleaf_quant_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        filtered: cell_filter != "unfiltered-pl",
        map: file("${prefix}/af_map", type: 'dir', optional: true), // missing if map_dir is provided
        quant: file("${prefix}/af_quant", type: 'dir'),
    )

    script:
    def args = simpleaf_quant_args ?: ''
    prefix = output_prefix ?: id

    // The first required input is either a mapping result directory, or the reads and index files for mapping.
    def mapping_args = mappingArgs(chemistry, reads, index, txp2gene, map_dir)

    // The second required input is a cell filtering strategy.
    def cf_option = cellFilteringArgs(cell_filter, number_cb, cb_list)

    // separate forward from reverse pairs
    """
    # export required var
    export ALEVIN_FRY_HOME=.

    # prep simpleaf
    simpleaf set-paths

    # run simpleaf quant
    simpleaf quant \\
        ${mapping_args} \\
        --resolution ${resolution} \\
        --output ${prefix} \\
        --threads ${task.cpus} \\
        --anndata-out \\
        ${cf_option} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    export ALEVIN_FRY_HOME=.

    mkdir -p ${prefix}/af_map
    mkdir -p ${prefix}/af_quant/alevin

    touch ${prefix}/af_map/map.rad
    touch ${prefix}/af_map/unmapped_bc_count.bin
    touch ${prefix}/af_quant/alevin/quants_mat_rows.txt
    touch ${prefix}/af_quant/map.collated.rad
    touch ${prefix}/af_quant/permit_freq.bin
    """
}

// We have mutual exclusive options for permit list generation.
// 1. 'k' (knee), which is a flag for the knee method and any value provided will be ignored;
// 2. 'f' (forced-cells), which takes an integer indicating the exact number of cells to recover;
// 3. 'e' (expect-cells), which takes an integer indicating the expected number of cells to recover;
// 4. 'x' (explicit-pl), which takes a string indicating the path to a valid permit list;
// 5. 'u' (unfiltered-pl), which takes an empty string (if `chemistry` is defined as "10xv2" or "10xv3"), or a string indicating the path to a valid white list file.
// The difference between (4) and (5) is that (4) contains the exact permit list to filter the observed barcodes, while (5) will use the white list to generate a permit list via barcode correction.

// We have two ways to take these options. `-u` is implied by the presence of the input `whitelist` channel. The options can also be passed as arguments to simpleaf_quant_args. Therefore, we must check two things:
// 1. if there is at least one of the options in the args list, and
// 2. if none of the four options are in the args list, there must be a non-empty whitelist channel.

def cellFilteringArgs(cell_filter_method: String, number_cb: Integer?, cb_list: Path?) -> String {
    def pl_options = ["knee", "forced-cells", "explicit-pl", "expect-cells", "unfiltered-pl"]

    // try catch unintentional underscore in method name
    def method = cell_filter_method.replaceAll('_', '-')

    def number = number_cb
    if (!method) {
        error("No cell filtering method was provided; cannot proceed.")
    }
    else if ("${!method}" in pl_options) {
        // upstream's `! method in pl_options` tests the Boolean `!method`, never in the list; kept as written
        error("Invalid cell filtering method, '${method}', was provided; cannot proceed. possible options are ${pl_options.join(',')}.")
    }

    // upstream passes an absent cb_list as `[]`, which a classic path input renders as the literal `[]`
    // (checked on Nextflow 26.10.7); kept so the command is unchanged
    def cb_list_arg = cb_list?.name ?: '[]'
    if (method == "unfiltered-pl") {
        return "--${method} ${cb_list_arg}"
    }
    else if (method == "explicit-pl") {
        return "--${method} ${cb_list_arg}"
    }
    else if (method == "knee") {
        return "--${method}"
    }
    else {
        if (!number) {
            error("Could not find the corresponding 'number' field for the cell filtering method '${method}'; please use the following format: [method:'${method}',number:3000].")
        }
        return "--${method} ${number}"
    }
}

def mappingArgs(chemistry: String?, reads: List<Path>, index: Path?, txp2gene: Path?, map_dir: Path?) -> String {
    if (map_dir) {
        if (reads) {
            error("Found both reads and map_dir. Please provide only one of the two.")
        }
        return "--map-dir ${map_dir}"
    }
    else {
        if (!reads) {
            error("Missing read files; could not proceed.")
        }
        if (!index) {
            error("Missing index files; could not proceed.")
        }
        if (!chemistry) {
            error("Missing chemistry; could not proceed.")
        }

        // transpose() and tuple assignment rewritten: transpose() keeps as many rows as the shortest pair,
        // so an odd read count leaves reverse null and the join below fails, as upstream's did
        def pairs = reads.collate(2)
        def rows = (0..<(reads.size() % 2 == 0 ? 2 : 1)).collect { i -> pairs.collect { pair -> pair[i] } }.toList()
        def forward = rows[0]
        def reverse = rows[1]

        def t2g = txp2gene ? "--t2g-map ${txp2gene}" : ""
        def mapping_args = """${t2g} \\
        --chemistry ${chemistry} \\
        --index ${index} \\
        --reads1 ${forward.join(",")} \\
        --reads2 ${reverse.join(",")}"""
        return mapping_args
    }
}
