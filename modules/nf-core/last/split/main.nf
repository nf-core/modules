// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process LAST_SPLIT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/05/05ff1dba1dcf86a28dd9d911ffcbc925175b370e77b5ea699ae421b8481556bc/data'
        : 'community.wave.seqera.io/library/last_gzip:40e65bc1d7d8624e'}"

    input:
    tuple val(meta), path(maf)

    output:
    tuple val(meta), path("*.maf.gz"), emit: maf
    tuple val(meta), path("*.tsv")   , emit: multiqc
    // last-dotplot has no --version option so let's use lastal from the same suite
    tuple val("${task.process}"), val('last'), eval("lastal --version | sed 's/lastal //'"), emit: versions_last, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if( "$maf" == "${prefix}.maf.gz" ) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    set -o pipefail

    # Statistics for MultiQC, computed in one pass over the MAF stream, which is passed on unchanged.
    # LAST reports genome sizes and sequence numbers at the beginning and end of the MAF files it outputs.
    # The alignment statistics count the same columns as maf-convert psl: matches and mismatches between
    # letters in ACGTU, ignoring case, and columns with a gap.
    function get_stats() { awk -v out="${prefix}.tsv" '
        BEGIN {
            OFS = "\\t"
            in_params = 1
        }

        function extract(line, regex,   s) {
            if (match(line, regex)) {
                s = substr(line, RSTART, RLENGTH)
                sub(/^[^=]*=/, "", s)   # strip up to "="
                return s
            }
            return ""
        }

        { print }   # Pass the MAF on.

        # Stop parsing parameters at the start of result section
        /^# Reference sequences=/ {
            in_params = 0
            ref_seq     = extract(\$0, "^# Reference sequences=[0-9]+")
            ref_letters = extract(\$0,                "letters=[0-9]+")
        }

        # Parse parameter lines only before Reference sequences
        /^#/ {
            if (in_params && gsub(/=/, "&") >= 5) {
                if (match(\$0, /s=([0-9]+)/)) {
                    strand_mode = substr(\$0, RSTART+2, RLENGTH-2)
                }
            }
        }

        /^# Query sequences=/ {
            qry_seq     = extract(\$0, "^# Query sequences=[0-9]+")
            qry_letters = extract(\$0,            "letters=[0-9]+")
        }

        /^a/ { target_row = "" }

        # Each alignment has two "s" lines: the target (reference) row, then the query row.
        /^s/ {
            if (target_row == "") {
                target_row = toupper(\$7)
            } else {
                query_row = toupper(\$7)
                n = length(target_row)
                for (i = 1; i <= n; i++) {
                    # Shortcut: 4 identical columns of letters in ACGTU are 4 matches.
                    chunk = substr(target_row, i, 4)
                    if (chunk == substr(query_row, i, 4) && chunk !~ /[^ACGTU]/) {
                        matches += length(chunk)
                        i += length(chunk) - 1
                        continue
                    }
                    t = substr(target_row, i, 1)
                    q = substr(query_row,  i, 1)
                    if (t == "-" || q == "-") {
                        gaps++
                    } else if (index("ACGTU", t) && index("ACGTU", q)) {
                        if (t == q) matches++; else mismatches++
                    }
                }
                target_row = ""
            }
        }

        END {
            if (strand_mode == 1) {
                ref_seq     /= 2
                ref_letters /= 2
            }
            alignmentLength       = matches + mismatches + gaps
            alignedBases          = matches + mismatches
            percentIdentity       = (alignmentLength > 0) ? (matches / alignmentLength * 100) : 0
            percentIdentityNoGaps = (alignmentLength > 0) ? (matches / alignedBases    * 100) : 0
            print "Sample",   "TotalAlignmentLength", "PercentIdentity", "PercentIdentityNoGaps", "TargetSequences", "TargetLength",  "QuerySequences", "QueryLength"   > out   # Header for MultiQC
            print "$meta.id", alignmentLength+0,      percentIdentity,   percentIdentityNoGaps,   ref_seq+0,         ref_letters+0,   qry_seq+0,        qry_letters+0   > out   # Data in TSV format
        }'
    }

    # The MAF files can be really big, so we stream them through the statistics and gzip instead of reading them each time.
    # Bash waits for every command of a pipeline, and pipefail reports their failures, so the outputs are complete when the script ends.
    zcat < $maf |
        last-split $args |
        get_stats |
        gzip --no-name > ${prefix}.maf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if( "$maf" == "${prefix}.maf.gz" ) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    echo "" | gzip > ${prefix}.maf.gz
    touch ${prefix}.tsv
    """
}
