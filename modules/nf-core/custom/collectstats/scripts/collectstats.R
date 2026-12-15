#!/usr/bin/env Rscript

# Usage: collectstats.R OUTFILE HAS_TRIMLOGS MERGETAB N_FCS FCS... [SAMPLE_ID SINGLE_END]...
# HAS_TRIMLOGS is 'true' or ''; MERGETAB is a file name or ''; SINGLE_END is 'true' or 'false'.

# All read counts joined into this table (n_post_trimming, n_non_contaminated,
# idxs_n_mapped/idxs_n_unmapped, and the featureCounts columns) are expected to use
# the same unit -- individual reads, with both mates of a pair counted separately,
# never fragments/pairs as a single unit -- so the columns stay directly comparable.
# This depends on how the upstream trimming/decontamination/alignment/counting steps
# are invoked (e.g. whether a paired-end-aware counting tool is asked to count reads
# or fragments), not on anything this module itself controls.

library(dplyr)
library(readr)
library(purrr)
library(tidyr)
library(stringr)

cli          <- commandArgs(trailingOnly = TRUE)
outfile      <- cli[1]
has_trimlogs <- cli[2] != ''
mergetab_arg <- cli[3]
n_fcs        <- as.integer(cli[4])
fcs          <- if ( n_fcs > 0 ) cli[5:(4 + n_fcs)] else character()
sample_args  <- if ( length(cli) > 4 + n_fcs ) cli[(5 + n_fcs):length(cli)] else character()
sample_ids   <- sample_args[c(TRUE, FALSE)]
sample_se    <- sample_args[c(FALSE, TRUE)] == 'true'

start    <- tibble(sample = sample_ids)

if ( has_trimlogs ) {
    se_ids <- sample_ids[sample_se]
    pe_ids <- sample_ids[!sample_se]
    trimming <- tibble(
        sample   = c(se_ids, pe_ids),
        tlogglob = c(paste0(se_ids, '.*_trimming_report.txt'), paste0(pe_ids, '_1.*_trimming_report.txt')),
        mult     = c(rep(1, length(se_ids)), rep(2, length(pe_ids)))
    ) %>%
        mutate(
            d = map(
                tlogglob,
                function(g) {
                    # Deliberately using Sys.glob() + readLines() rather than shelling
                    # out to grep/sed via pipe(sprintf(...)): the glob and file content
                    # are only ever passed as R function arguments here, never
                    # interpolated into a shell command string.
                    f <- Sys.glob(g)[1]
                    line <- grep('Reads written \\(passing filters\\)', readLines(f), value = TRUE)
                    n <- as.integer(gsub(',', '', sub(' .*', '', sub('.*: *', '', line))))
                    tibble(n_post_trimming = n)
                }
            )
        ) %>%
        unnest(d) %>%
        transmute(sample, n_post_trimming = n_post_trimming * mult)
} else {
    trimming <- tibble(sample = character(), n_post_trimming = integer())
}

# Reading each idxstats file directly instead of shelling out to grep, to avoid
# passing a sample-derived filename through a shell command string.
idxs <- tibble(fname = Sys.glob('*.idxstats')) %>%
    mutate(
        sample = str_remove(basename(fname), '.idxstats'),
        d = map(
            fname,
            \(f) {
                read_tsv(f, col_names = c('chr', 'length', 'idxs_n_mapped', 'idxs_n_unmapped'), col_types = 'ciii') %>%
                    filter(chr != '*') %>%
                    summarise(idxs_n_mapped = sum(idxs_n_mapped), idxs_n_unmapped = sum(idxs_n_unmapped))
            }
        )
    ) %>%
    unnest(d) %>%
    select(-fname)

# Column types given by name rather than position: this only depends on the
# feature-counts input's columns existing and being correctly typed, not also on
# their order, so a future column reorder upstream won't silently misparse here.
# Only sample and count are read, one file at a time, so memory does not grow with
# the number of files, and the files need not have the same other columns.
counts <- map(
    fcs,
    function(f) {
        read_tsv(
            f,
            col_types = cols_only(sample = col_character(), count = col_integer())
        ) %>%
            group_by(sample) %>%
            summarise(count = sum(count)) %>%
            mutate(feature = str_replace(f, '^[^.]+\\.([^.]+)\\..*', '\\1'))
    }
) %>%
    list_rbind() %>%
    group_by(sample, feature) %>%
    summarise(count = sum(count), .groups = 'drop') %>%
    pivot_wider(names_from = feature, values_from = count, values_fill = 0)

# Reading each bbduk log directly (instead of shelling out to grep/sed) avoids
# passing a sample-derived filename through a shell command string.
bbduk <- tibble(sample = character(), n_non_contaminated = integer())
for ( f in Sys.glob('*.bbduk.log') ) {
    s <- str_remove(f, '.bbduk.log')
    line <- grep('Result:', readLines(f), value = TRUE)
    n <- as.integer(sub(' reads.*', '', sub('Result:[[:space:]]*', '', line)))
    bbduk <- bbduk %>% union(tibble(n_non_contaminated = n, sample = s))
}
if ( nrow(bbduk) == 0 ) bbduk <- bbduk %>% select(sample)

# Add in stats from taxonomy and function, if provided
if ( mergetab_arg != '' ) {
    mergetab <- read_tsv(mergetab_arg, show_col_types = FALSE)
} else {
    mergetab <- tibble(sample = character())
}

# Write output
start %>%
    left_join(trimming, by = join_by(sample)) %>%
    left_join(bbduk, by = join_by(sample)) %>%
    left_join(idxs, by = join_by(sample)) %>%
    left_join(counts, by = join_by(sample)) %>%
    left_join(mergetab, by = join_by(sample)) %>%
    arrange(sample) %>%
    write_tsv(outfile)
