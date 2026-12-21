# Script of the LAST_LASTAL module.  Nextflow interpolates it like a script block:
# the dollar signs and backslashes of bash and awk are escaped, and it sees the process inputs and task,
# but not the variables of the script block.
set -o pipefail

prefix="${task.ext.prefix ?: meta.id}"
INDEX_NAME=\$(basename \$(ls $index/*.des) .des)

# Statistics for MultiQC, computed in one pass over the MAF stream, which is passed on unchanged.
# LAST reports genome sizes and sequence numbers at the beginning and end of the MAF files it outputs.
# The alignment statistics count the same columns as maf-convert psl: matches and mismatches between
# letters in ACGTU, ignoring case, and columns with a gap.  They assume nucleotide alignments: in protein
# or DNA-to-protein alignments (lastal -F), only the amino acids A, C, G, T and U would be counted.
function get_stats() { awk -v out="\$prefix.tsv" '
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
lastal \\
    -P $task.cpus \\
    ${param_file ? '-p ' + param_file : ''} \\
    ${task.ext.args ?: ''} \\
    ${index}/\$INDEX_NAME \\
    $fastx |
    get_stats |
    gzip --no-name > \$prefix.maf.gz
