#!/usr/bin/env bash
set -euo pipefail

# Staging an index changes its time stamps, which BBSplit rejects: link every index file
# into a writable copy and rewrite the time stamp recorded in each summary.txt.
if [ "${use_index}" == "true" ]; then
    find input_index/ref -type f | while read -r f; do
        target="index_writable/\${f#input_index/}"
        mkdir -p "\$(dirname "\$target")"
        [[ \$(basename "\$f") == "summary.txt" ]] && cp "\$f" "\$target" || ln -s "\$(realpath "\$f")" "\$target"
    done
    find index_writable/ref/genome -name summary.txt | while read -r summary_file; do
        src=\$(grep '^source' "\$summary_file" | cut -f2- -d\$'\\t' | sed 's|.*/ref/|index_writable/ref/|')
        mod=\$(echo "System.out.println(java.nio.file.Files.getLastModifiedTime(java.nio.file.Paths.get(\\"\$src\\")).toMillis());" | jshell -J-Djdk.lang.Process.launchMechanism=vfork - 2>/dev/null | grep -oE '^[0-9]{12,14}\$')
        sed -e 's|bbsplit_index/ref|index_writable/ref|' -e "s|^last modified.*|last modified\\t\$mod|" "\$summary_file" > "\${summary_file}.tmp" && mv "\${summary_file}.tmp" "\$summary_file"
    done
fi

bbsplit.sh \\
    -Xmx${avail_mem}M \\
    ${index_files} \\
    threads=${task.cpus} \\
    ${fastq_in} \\
    ${fastq_out} \\
    ${refstats_cmd} \\
    ${scafstats_cmd} \\
    ${unmapped_cmd} \\
    ${bamscript_cmd} \\
    ${args} 2>| >(tee "${prefix}.log" >&2)

# The summary.txt files record absolute paths, which would make the index unusable elsewhere
if [ -d bbsplit_build/ref/genome ]; then
    find bbsplit_build/ref/genome -name summary.txt | while read -r summary_file; do
        sed "s|^source.*|source\\t\$(grep '^source' "\$summary_file" | cut -f2- -d\$'\\t' | sed 's|.*/bbsplit_build|bbsplit_index|')|" "\$summary_file" > "\${summary_file}.tmp" && mv "\${summary_file}.tmp" "\$summary_file"
    done
    mv bbsplit_build bbsplit_index
fi
