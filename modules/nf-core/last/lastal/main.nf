// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LAST_LASTAL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        param_file: Path?,
        index: Path,
        last_lastal_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        maf: file("*.maf.gz"),
        multiqc: file("*.tsv"),
    )

    script:
    def args = last_lastal_args ?: ''
    def prefix = output_prefix ?: id
    def trained_params = param_file ? "-p ${param_file}" : ''
    """
    INDEX_NAME=\$(basename \$(ls ${index}/*.des) .des)
    set -o pipefail

    # LAST reports genome sizes and sequence number at the beginning and end of the MAF files it outputs.
    function get_genome_stats() { awk '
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

        END {
        if (strand_mode == 1) {
            ref_seq     /= 2
            ref_letters /= 2
        }

            print "TargetSequences", "TargetLength", "QuerySequences", "QueryLength"    # Header for MultiQC
            print ref_seq+0,         ref_letters+0,  qry_seq+0,         qry_letters+0   # Data in TSV format
        }'
    }

    # The MAF files do not report number of matches directly, but we can compute it easily via conversion to PSL format and then extract them.
    function calculate_psl_metrics() {
        awk 'BEGIN {
            OFS="\\t";
            FS="\\t";  # Set field separator as tab
            totalMatches = 0;
            totalAlignmentLength = 0;
            totalAlignedBases = 0;
        }
        {
            totalMatches         += \$1 +       \$3            ;  # Sum matches          and repMatches
            totalAlignmentLength += \$1 + \$2 + \$3 + \$6 + \$8;  # Sum matches, misMatches, repMatches, qBaseInsert, and tBaseInsert
            totalAlignedBases    += \$1 + \$2 + \$3            ;  # Sum matches, misMatches, repMatches
        }
        END {
            percentIdentity       = (totalAlignmentLength > 0) ? (totalMatches / totalAlignmentLength * 100) : 0;
            percentIdentityNoGaps = (totalAlignmentLength > 0) ? (totalMatches / totalAlignedBases    * 100) : 0;
            print "Sample",  "TotalAlignmentLength", "PercentIdentity", "PercentIdentityNoGaps";  # Header for MultiQC
            print "${id}", totalAlignmentLength,   percentIdentity,   percentIdentityNoGaps;   # Data in TSV format
        }'
    }

    # The MAF files can be really big, so we stream them in the awk functions and gzip instead of reading them each time.
    lastal \\
        -P ${task.cpus} \\
        ${trained_params} \\
        ${args} \\
        ${index}/\$INDEX_NAME \\
        ${fastx} |
        tee >(get_genome_stats > ${prefix}.genomestats.txt) |
        tee >(gzip --no-name   > ${prefix}.maf.gz) |
        maf-convert psl |
        calculate_psl_metrics  > ${prefix}.alignmentstats.txt

    # Combine the two stats file into one for MultiQC.
    paste ${prefix}.alignmentstats.txt ${prefix}.genomestats.txt > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    INDEX_NAME=STUB
    echo "" | gzip > ${prefix}.\$INDEX_NAME.maf.gz
    touch ${prefix}.tsv
    """
}
