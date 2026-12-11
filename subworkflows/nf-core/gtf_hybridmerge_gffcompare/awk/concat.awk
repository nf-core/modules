# Backbone + novel concat with synthesised parent gene rows
#
# Inputs, in the order main.nf stages them: backbone GTF, filtered novel GTF
# and, when a blacklist ran, the novel GTF after `bedtools intersect -v`.
# A novel transcript is dropped whole when the blacklist removed any of its exons.
# Novel gene_ids absent from the backbone get a gene row spanning their
# surviving transcripts. Novel rows without a transcript_id are dropped.

BEGIN {
    FS = "\t"; OFS = "\t"
    nfiles = ARGC - 1
    if (nfiles != 2 && nfiles != 3) { err = "expected 2 or 3 input files, got " nfiles; exit 1 }
    blacklisted = (nfiles == 3)
}

/^#/ { next }

# Under `-v` the blacklisted file is a verbatim row subset of the novel file.
ARGIND == 3 {
    if (!($0 in novel_line) || --novel_line[$0] < 0) {
        err = "blacklisted GTF is not a row subset of the novel GTF; BEDTOOLS_INTERSECT ext.args must keep -v"
        exit 1
    }
    if ($3 != "transcript" && match($9, /transcript_id "([^"]+)"/, t)) kept_children[t[1]]++
    next
}

ARGIND == 1 && $3 == "gene" {
    if (match($9, /gene_id "([^"]+)"/, m)) gene_seen[m[1]] = 1
}

{
    lines[++nlines] = $0
    if ($3 == "transcript") tx_idx[++ntx] = nlines
    if (ARGIND == 2) {
        tid = match($9, /transcript_id "([^"]+)"/, t) ? t[1] : ""
        line_tid[nlines] = tid
        if ($3 != "transcript" && tid != "") n_children[tid]++
        if (blacklisted) novel_line[$0]++
    }
}

END {
    if (err) { print "concat.awk: " err > "/dev/stderr"; exit 1 }

    if (blacklisted)
        for (tid in n_children)
            if (kept_children[tid] < n_children[tid]) dropped[tid] = 1

    for (i = 1; i <= nlines; i++)
        if ((i in line_tid) && (line_tid[i] == "" || (line_tid[i] in dropped))) skip[i] = 1

    for (k = 1; k <= ntx; k++) {
        i = tx_idx[k]
        if (i in skip) continue
        split(lines[i], f, "\t")
        if (match(f[9], /gene_id "([^"]+)"/, m) && !(m[1] in gene_seen)) {
            gid = m[1]
            if (!(gid in min_start) || f[4] + 0 < min_start[gid]) min_start[gid] = f[4] + 0
            if (!(gid in max_end)   || f[5] + 0 > max_end[gid])   max_end[gid]   = f[5] + 0
            if (!(gid in tx_chr)) { tx_chr[gid] = f[1]; tx_src[gid] = f[2]; tx_strand[gid] = f[7] }
        }
    }

    for (i = 1; i <= nlines; i++) {
        if (i in skip) continue
        line = lines[i]
        n = split(line, f, "\t")
        if (n >= 8 && f[3] == "transcript" && match(line, /gene_id "([^"]+)"/, m)) {
            gid = m[1]
            if (!(gid in gene_seen) && !(gid in synth)) {
                print tx_chr[gid], tx_src[gid], "gene", min_start[gid], max_end[gid], ".", tx_strand[gid], ".", "gene_id \"" gid "\";"
                synth[gid] = 1
            }
        }
        print line
    }
}
