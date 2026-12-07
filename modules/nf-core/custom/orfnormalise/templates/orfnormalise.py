#!/usr/bin/env python3
"""Normalise an ORF caller's per-sample output to a unified BED12 + sidecar TSV.

One template, five callers. The `caller` val input (one of ribocode,
ribotish, ribotricer, rpbp, price) selects the per-caller parser,
classifier and score mapper.

`orf_class` is purely positional: it records where the ORF sits relative to
the annotated CDS and never encodes its length. Use the `is_smorf` column to
select small ORFs.

Harmonised orf_class vocabulary written into the sidecar TSV:
    canonical_cds: ORF maps to an annotated CDS (including truncated /
                   extended variants of one).
    uORF:          upstream ORF, not overlapping the CDS.
    uoORF:         upstream ORF overlapping the CDS out of frame.
    dORF:          downstream ORF, not overlapping the CDS.
    doORF:         downstream ORF overlapping the CDS out of frame.
    intORF:        ORF contained within the CDS, out of frame.
    novel_u:       novel / intergenic ORF not assigned to an annotated CDS.
    other:         anything a caller cannot place, including ribotricer's
                   `internal` fall-through and PRICE's `intronic`.

Not every caller can report every class. Ribo-TISH's `5'UTR` covers both uORF
and uoORF (tisType() tests only the start position) and PRICE's enum has no
doORF, so absence of a class for one caller is a tool limitation rather than
evidence about the ORF. `orf_type_native` carries the caller's own label so
these decisions stay auditable.

Rp-Bp's predicted-orfs BED has no ORF-type column: its labels come from the
orfs-labels file of rpbp/preparegenome (third input), joined on the ORF id.

`orf_class_genomic` places each ORF against the reference annotation in the GTF,
independently of the caller and of the transcript it was called on. Reference
transcripts are those without the novel marker (`--novel-attribute`, default
class_code); transcripts whose biotype is in `--noncoding-biotypes` (default
nonsense_mediated_decay,non_stop_decay) count as non-coding. Against each
same-strand reference transcript T, first match wins:
    canonical_cds: ORF blocks equal T's CDS or CDS+stop (3' end +-3 bp allowed).
    cds_variant:   ends at T's stop, otherwise different.
    cds_inframe:   does not share T's stop; at least half of the bases shared
                   with the CDS are in its frame.
    intORF:        inside the CDS, entirely out of frame.
    uoORF / doORF: starts upstream / ends downstream of the CDS, overlapping it
                   out of frame.
    uORF / dORF:   on T's exons, entirely upstream / downstream of the CDS.
    ncORF:         on a non-coding T, touching no coding CDS.
    other:         on T's exons, none of the above.
    intronic:      within T's span, on none of its exons.
The most specific class over all T wins (in this order); antisense / intergenic
when no same-strand reference transcript overlaps. `gffcompare_class_code` is
the novel marker of the ORF's own transcript. Both are empty without a GTF.
Frame comes from the 5' CDS phase; programmed frameshifts and selenocysteine
are not modelled.

Source-column choice for the per-ORF score, ORF-type classification, and
length-derivation is configurable via ext.args:

    --score-field NAME       Override the column read into `score`.
    --orf-type-field NAME    Override the column read into `orf_type`
                             (before classification; for rpbp, a column of
                             the orfs-labels file).
    --length-field NAME      Override the nucleotide-length column used to
                             derive `aa_length` (applies to callers that
                             derive length from a column: ribocode,
                             ribotricer, rpbp).
    --aa-length-field NAME   Override a direct aa-length column (ribotish
                             only - the only caller emitting AALen).
    --smorf-max-aa N         Maximum aa_length flagged in `is_smorf`
                             (default 100). Affects the flag only, never
                             `orf_class`.
    --novel-attribute NAME   GTF attribute marking novel transcripts
                             (default class_code).
    --noncoding-biotypes L   Comma-separated biotypes treated as non-coding
                             (default nonsense_mediated_decay,non_stop_decay;
                             '' for none).

Defaults are per-caller and listed in DEFAULT_FIELDS below; if a column
chain is provided, the parser walks it in order. The resolved column
name for each field is written into the TSV header as a
`# parser_columns: ...` comment line for downstream provenance.
"""

import argparse
import csv
import gzip
import io
import math
import platform
import re
import shlex
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import yaml

csv.field_size_limit(sys.maxsize)

# Bumped whenever the orf_class vocabulary changes, so a published catalogue
# self-identifies which vocabulary produced it.
ORF_CLASS_VOCABULARY = 2

CALLER = "${caller}"
INPUT = Path("${orfs_table}")
GTF = Path("${gtf}")
ORF_LABELS = "${orf_labels}"
SAMPLE_ID = "${sample_id}"
OUT_BED = Path("${prefix}.bed12")
OUT_TSV = Path("${prefix}.tsv")

TSV_HEADER = (
    "orf_id\\tcaller\\tsample_id\\tchrom\\tstart\\tend\\tstrand\\t"
    "gene_id\\ttranscript_id\\torf_class\\taa_length\\tscore\\torf_type_native\\tis_smorf\\t"
    "orf_class_genomic\\tgffcompare_class_code"
)
ORF_CLASS_GENOMIC_VOCABULARY = 1

# Per-caller default field-name preference chains. Each list is walked in
# order until a row supplies a usable (non-empty, non-"None") value.
# `None` means the field is not column-read for that caller (derived
# elsewhere or absent from the source format).
DEFAULT_FIELDS = {
    "ribocode": {
        "score": ["pval_combined", "Pval_combined"],
        "orf_type": ["ORF_type", "Type"],
        "length": ["ORF_length", "ORFlength"],
        "aa_length": None,
    },
    "ribotish": {
        "score": ["FisherPvalue", "Pvalcombined", "RiboPvalue", "TISPvalue", "Pvalue"],
        "orf_type": ["TisType", "TISType"],
        "length": None,
        "aa_length": ["AALen"],
    },
    "ribotricer": {
        "score": ["phase_score"],
        "orf_type": ["ORF_type"],
        "length": ["length"],
        "aa_length": None,
    },
    "rpbp": {
        "score": ["bayes_factor_mean"],
        "orf_type": ["orf_type"],
        "length": ["orf_len"],
        "aa_length": None,
    },
    "price": {
        "score": ["p value", "p_value"],
        "orf_type": ["Type"],
        "length": None,
        "aa_length": None,
    },
}

# RPBP predicted-orfs BED column names (the file ships a `#`-prefixed
# header but we keep our internal names clean).
RPBP_COLUMNS = [
    "seqname",
    "start",
    "end",
    "id",
    "score",
    "strand",
    "thick_start",
    "thick_end",
    "color",
    "num_exons",
    "exon_lengths",
    "exon_genomic_relative_starts",
    "orf_num",
    "orf_len",
    "p_translated_mean",
    "p_translated_var",
    "p_background_mean",
    "p_background_var",
    "bayes_factor_mean",
    "bayes_factor_var",
    "chi_square_p",
    "x_1_sum",
    "x_2_sum",
    "x_3_sum",
    "profile_sum",
]


_ATTR_RE = re.compile(r'(\\w+)\\s+"([^"]*)"')


@dataclass
class Transcript:
    transcript_id: str
    gene_id: str
    chrom: str
    strand: str
    exons: list
    cds: list = field(default_factory=list)
    stop_codon: list = field(default_factory=list)
    phase5: int = 0
    novel_code: str = ""
    biotype: str = ""
    tags: frozenset = frozenset()

    @property
    def length(self):
        return sum(e[1] - e[0] for e in self.exons)


# ----------------------------------------------------------------------------
# Small shared helpers
# ----------------------------------------------------------------------------


def clamp1000(x):
    return max(0, min(1000, int(round(x))))


def _resolve_chain(caller, field_key, override):
    if override:
        return [override]
    return DEFAULT_FIELDS[caller].get(field_key) or []


def pick(row, fields, resolved, key):
    """Return the first usable value for `key` from this row, walking the
    resolved column chain in `fields[key]`. Records the column actually read
    in `resolved[key]` for provenance. Returns None if nothing usable."""
    for col in fields.get(key) or []:
        val = row.get(col)
        if val is None or val == "" or val == "None":
            continue
        resolved[key] = col
        return val
    return None


def aa_from_length(row, fields, resolved):
    """Derive aa_length from a nucleotide-length column (ribocode/ribotricer/rpbp)."""
    raw = pick(row, fields, resolved, "length")
    try:
        nt = int(raw) if raw else 0
    except (TypeError, ValueError):
        nt = 0
    return max(0, (nt - 3) // 3) if nt > 0 else 0


def parse_intervals(s, seps=("-",)):
    """Parse comma-separated 1-based inclusive `start<sep>end` tokens into
    sorted 0-based half-open (start, end) blocks. `seps` is tried in order
    per token (ribotish blocks use ':' or '-'; ribotricer coords use '-')."""
    if not s:
        return []
    out = []
    for tok in s.split(","):
        tok = tok.strip()
        pair = None
        for sep in seps:
            if sep in tok:
                pair = tok.split(sep, 1)
                break
        if pair is None:
            continue
        try:
            a_i, b_i = int(pair[0]), int(pair[1])
        except ValueError:
            continue
        if b_i < a_i:
            a_i, b_i = b_i, a_i
        out.append((a_i - 1, b_i))
    out.sort()
    return out


# ----------------------------------------------------------------------------
# I/O + GTF helpers
# ----------------------------------------------------------------------------


def open_text(path):
    p = Path(path)
    if str(p).endswith(".gz"):
        return io.TextIOWrapper(gzip.open(p, "rb"), encoding="utf-8")
    return open(p, encoding="utf-8")


def parse_attributes(field):
    return dict(_ATTR_RE.findall(field))


def load_transcripts(gtf_path, novel_attribute="class_code"):
    """Parse transcript, exon, CDS and stop_codon rows; return ({transcript_id: Transcript}, GtfSummary)."""
    p = Path(gtf_path)
    summary = GtfSummary()
    if not p.is_file() or p.stat().st_size == 0:
        return {}, summary
    by_tid = {}
    chromosomes = set()
    has_tx_row = set()
    tx_row_code = {}
    any_row_code = {}
    tags = defaultdict(set)
    cds_rows = defaultdict(list)
    with open_text(gtf_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\\n").split("\\t")
            if len(parts) < 9:
                continue
            chromosomes.add(parts[0])
            feature = parts[2]
            if feature not in _GTF_FEATURES:
                continue
            attrs = parse_attributes(parts[8])
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            tx = by_tid.get(tid)
            if tx is None:
                tx = Transcript(
                    transcript_id=tid,
                    gene_id=attrs.get("gene_id", ""),
                    chrom=parts[0],
                    strand=parts[6],
                    exons=[],
                )
                by_tid[tid] = tx
            if feature == "exon" and not tx.exons:
                tx.gene_id = attrs.get("gene_id", "")
                tx.chrom, tx.strand = parts[0], parts[6]
            biotype = attrs.get("transcript_biotype") or attrs.get("transcript_type") or ""
            code = attrs.get(novel_attribute, "")
            if feature == "transcript":
                has_tx_row.add(tid)
                if biotype:
                    tx.biotype = biotype
                if code:
                    tx_row_code[tid] = code
            else:
                if biotype and not tx.biotype:
                    tx.biotype = biotype
                if code and tid not in any_row_code:
                    any_row_code[tid] = code
            tags[tid].update(_TAG_RE.findall(parts[8]))
            block = (int(parts[3]) - 1, int(parts[4]))
            if feature == "exon":
                tx.exons.append(block)
            elif feature == "CDS":
                tx.cds.append(block)
                cds_rows[tid].append((block, parts[7]))
            elif feature == "stop_codon":
                tx.stop_codon.append(block)
    n_phase_dot = 0
    for tid, tx in by_tid.items():
        tx.exons.sort()
        tx.cds = coalesce(tx.cds)
        tx.stop_codon = coalesce(tx.stop_codon)
        tx.tags = frozenset(tags[tid])
        tx.novel_code = tx_row_code.get(tid) or any_row_code.get(tid, "")
        if cds_rows[tid]:
            rows5 = cds_rows[tid]
            _, phase = min(rows5) if tx.strand == "+" else max(rows5, key=lambda r: r[0][1])
            tx.phase5 = int(phase) if phase in ("0", "1", "2") else 0
            if phase == "." and not tx.novel_code:
                n_phase_dot += 1
    real = {tid: tx for tid, tx in by_tid.items() if tx.exons or tx.cds}
    summary.chromosomes = frozenset(chromosomes)
    summary.has_transcript_rows = bool(has_tx_row)
    summary.n_marked = sum(1 for tx in real.values() if tx.novel_code)
    summary.n_unmarked = len(real) - summary.n_marked
    summary.n_orphan_unmarked = sum(
        1 for tid, tx in real.items() if not tx.novel_code and tx.exons and tid not in has_tx_row
    )
    summary.n_cds_without_biotype = sum(1 for tx in real.values() if not tx.novel_code and tx.cds and not tx.biotype)
    summary.n_phase_dot = n_phase_dot
    return real, summary


def transcript_to_genomic_blocks(tx, tx_start_0, tx_end_excl):
    if tx_end_excl <= tx_start_0:
        return []
    length = tx.length
    if tx_start_0 < 0 or tx_end_excl > length:
        tx_start_0 = max(0, tx_start_0)
        tx_end_excl = min(length, tx_end_excl)
        if tx_end_excl <= tx_start_0:
            return []
    blocks = []
    if tx.strand == "+":
        cumulative = 0
        for gs, ge in tx.exons:
            esize = ge - gs
            exon_mrna_start = cumulative
            exon_mrna_end = cumulative + esize
            lo = max(tx_start_0, exon_mrna_start)
            hi = min(tx_end_excl, exon_mrna_end)
            if hi > lo:
                gstart = gs + (lo - exon_mrna_start)
                gend = gs + (hi - exon_mrna_start)
                blocks.append((gstart, gend))
            cumulative = exon_mrna_end
    else:
        cumulative = 0
        for gs, ge in reversed(tx.exons):
            esize = ge - gs
            exon_mrna_start = cumulative
            exon_mrna_end = cumulative + esize
            lo = max(tx_start_0, exon_mrna_start)
            hi = min(tx_end_excl, exon_mrna_end)
            if hi > lo:
                gend = ge - (lo - exon_mrna_start)
                gstart = ge - (hi - exon_mrna_start)
                blocks.append((gstart, gend))
            cumulative = exon_mrna_end
        blocks.sort()
    return blocks


def emit_bed12(chrom, blocks, name, score, strand):
    if not blocks:
        return ""
    start = blocks[0][0]
    end = blocks[-1][1]
    block_count = len(blocks)
    block_sizes = ",".join(str(b[1] - b[0]) for b in blocks) + ","
    block_starts = ",".join(str(b[0] - start) for b in blocks) + ","
    return "\\t".join(
        [
            chrom,
            str(start),
            str(end),
            name,
            str(score),
            strand,
            str(start),
            str(end),
            "0",
            str(block_count),
            block_sizes,
            block_starts,
        ]
    )


def emit_tsv_row(
    orf_id,
    caller,
    sample_id,
    chrom,
    start,
    end,
    strand,
    gene_id,
    transcript_id,
    orf_class,
    aa_length,
    score,
    orf_type_native,
    is_smorf,
    orf_class_genomic="",
    gffcompare_class_code="",
):
    return "\\t".join(
        [
            orf_id,
            caller,
            sample_id,
            chrom,
            str(start),
            str(end),
            strand,
            gene_id,
            transcript_id,
            orf_class,
            str(aa_length),
            str(score),
            orf_type_native,
            "1" if is_smorf else "0",
            orf_class_genomic,
            gffcompare_class_code,
        ]
    )


def write_outputs(bed_path, tsv_path, bed_lines, tsv_rows, parser_columns, unmapped, smorf_max_aa, genomic):
    bed_lines = [line for line in bed_lines if line]
    with open(bed_path, "w") as bh:
        for line in bed_lines:
            bh.write(line + "\\n")
    with open(tsv_path, "w") as th:
        pc = " ".join(f"{k}={v}" for k, v in parser_columns.items() if v)
        # Always 0: main() aborts on an unmapped token before writing.
        provenance = (
            f"# parser_columns: caller={CALLER} {pc}"
            f" unmapped_orf_type={sum(unmapped.values())}"
            f" orf_class_vocabulary={ORF_CLASS_VOCABULARY} smorf_max_aa={smorf_max_aa}"
        )
        if unmapped:
            provenance += f" unmapped_tokens={','.join(sorted(unmapped))}"
        provenance += f" orf_class_genomic_vocabulary={ORF_CLASS_GENOMIC_VOCABULARY}"
        provenance += "".join(f" {k}={v}" for k, v in genomic.items())
        th.write(provenance + "\\n")
        th.write(TSV_HEADER + "\\n")
        for r in tsv_rows:
            th.write(r + "\\n")


# ----------------------------------------------------------------------------
# Genomic class: where an ORF sits relative to the reference annotation
# ----------------------------------------------------------------------------

GENOMIC_CLASS_ORDER = [
    "canonical_cds",
    "cds_variant",
    "cds_inframe",
    "intORF",
    "uoORF",
    "doORF",
    "uORF",
    "dORF",
    "ncORF",
    "other",
    "intronic",
    "antisense",
    "intergenic",
]
_GENOMIC_RANK = {c: i for i, c in enumerate(GENOMIC_CLASS_ORDER)}
_TAG_RE = re.compile(r'\\btag "([^"]+)"')
_GTF_FEATURES = ("transcript", "exon", "CDS", "stop_codon")


@dataclass
class GtfSummary:
    chromosomes: frozenset = frozenset()
    has_transcript_rows: bool = False
    n_marked: int = 0
    n_unmarked: int = 0
    n_orphan_unmarked: int = 0
    n_cds_without_biotype: int = 0
    n_phase_dot: int = 0


def coalesce(blocks):
    out = []
    for s, e in sorted(blocks):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def overlap_bases(a, b):
    total, i, j = 0, 0, 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo:
            total += hi - lo
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def _in_blocks(base, blocks):
    return any(s <= base < e for s, e in blocks)


def _five_base(blocks, strand):
    return blocks[0][0] if strand == "+" else blocks[-1][1] - 1


def _three_base(blocks, strand):
    return blocks[-1][1] - 1 if strand == "+" else blocks[0][0]


def _upstream(a, b, strand):
    """True if base `a` lies 5' of base `b` on `strand`."""
    return a < b if strand == "+" else a > b


class Spliced:
    """Spliced coordinates over a block list, offset 0 at the 5'-most base."""

    def __init__(self, blocks, strand):
        self.strand = strand
        self.blocks = blocks if strand == "+" else list(reversed(blocks))
        self.starts = []
        n = 0
        for s, e in self.blocks:
            self.starts.append(n)
            n += e - s
        self.length = n

    def offset(self, base):
        for (s, e), o in zip(self.blocks, self.starts):
            if s <= base < e:
                return o + (base - s if self.strand == "+" else e - 1 - base)
        return None

    def base(self, off):
        if off < 0 or off >= self.length:
            return None
        for (s, e), o in zip(self.blocks, self.starts):
            if o <= off < o + (e - s):
                return s + (off - o) if self.strand == "+" else e - 1 - (off - o)
        return None

    def slice(self, a, b):
        """Genomic blocks (sorted) for spliced offsets [a, b)."""
        out = []
        for (s, e), o in zip(self.blocks, self.starts):
            lo, hi = max(a, o), min(b, o + (e - s))
            if hi > lo:
                if self.strand == "+":
                    out.append((s + lo - o, s + hi - o))
                else:
                    out.append((e - (hi - o), e - (lo - o)))
        return sorted(out)


class RefTranscript:
    def __init__(self, tx, coding):
        self.tid = tx.transcript_id
        self.strand = tx.strand
        self.exons = coalesce(list(tx.exons) + list(tx.cds) + list(tx.stop_codon))
        self.span = (self.exons[0][0], self.exons[-1][1])
        self.coding = coding
        if not coding:
            return
        self.start_nf = "cds_start_NF" in tx.tags
        self.end_nf = "cds_end_NF" in tx.tags
        self.phase5 = tx.phase5
        self.cds = coalesce(tx.cds)
        self.cdsp = coalesce(list(tx.cds) + list(tx.stop_codon))
        self.cds5 = _five_base(self.cds, self.strand)
        self.cdsp3 = _three_base(self.cdsp, self.strand)
        self.cdsp_spliced = Spliced(self.cdsp, self.strand)
        sp = Spliced(self.exons, self.strand)
        o5 = sp.offset(self.cds5)
        ends = [sp.offset(_three_base(self.cds, self.strand)), sp.offset(self.cdsp3)]
        deltas = (0,) if self.end_nf else (-3, 0, 3)
        self.stop_window = set()
        self.canonical = set()
        for e in ends:
            if e is None:
                continue
            for d in deltas:
                base = sp.base(e + d)
                if base is None:
                    continue
                self.stop_window.add(base)
                if o5 is not None and e + d >= o5:
                    self.canonical.add(tuple(coalesce(sp.slice(o5, e + d + 1))))
        self.canonical.add(tuple(self.cds))
        self.canonical.add(tuple(self.cdsp))

    def frame_overlap(self, orf, orf_spliced):
        """(in_frame, out_of_frame) shared bases with CDS', by interval arithmetic."""
        n_in = n_out = 0
        for s, e in orf:
            for cs, ce in self.cdsp:
                lo, hi = max(s, cs), min(e, ce)
                if hi <= lo:
                    continue
                anchor = lo if self.strand == "+" else hi - 1
                j = orf_spliced.offset(anchor)
                k = self.cdsp_spliced.offset(anchor)
                if (j - k + self.phase5) % 3 == 0:
                    n_in += hi - lo
                else:
                    n_out += hi - lo
        return n_in, n_out


class ReferenceIndex:
    """Binned (chrom, strand) index of reference transcript spans."""

    def __init__(self, transcripts, noncoding_biotypes, bin_size=100_000):
        self.bin_size = bin_size
        self.bins = defaultdict(list)
        for tx in transcripts.values():
            if tx.novel_code or tx.strand not in ("+", "-") or not (tx.exons or tx.cds):
                continue
            coding = bool(tx.cds) and tx.biotype not in noncoding_biotypes
            ref = RefTranscript(tx, coding)
            for b in range(ref.span[0] // bin_size, (ref.span[1] - 1) // bin_size + 1):
                self.bins[(tx.chrom, tx.strand, b)].append(ref)

    def overlapping(self, chrom, strand, blocks):
        seen = {}
        for b in range(blocks[0][0] // self.bin_size, (blocks[-1][1] - 1) // self.bin_size + 1):
            for ref in self.bins.get((chrom, strand, b), ()):
                if ref.tid not in seen and overlap_bases(blocks, [ref.span]) > 0:
                    seen[ref.tid] = ref
        return list(seen.values())


def _classify_against(orf, orf_spliced, strand, ref, touches_coding_cds):
    exonic = overlap_bases(orf, ref.exons) > 0
    if not ref.coding:
        if exonic and not touches_coding_cds:
            return "ncORF"
        return "other" if exonic else "intronic"
    if tuple(orf) in ref.canonical:
        return "canonical_cds"
    o5, o3 = _five_base(orf, strand), _three_base(orf, strand)
    if o3 in ref.stop_window:
        return "cds_variant"
    n_in, n_out = ref.frame_overlap(orf, orf_spliced)
    if n_in > 0 and n_in >= n_out:
        return "cds_inframe"
    orf_len = sum(e - s for s, e in orf)
    if n_in == 0 and overlap_bases(orf, ref.cdsp) == orf_len:
        return "intORF"
    if not ref.start_nf and n_in == 0 and n_out > 0 and _upstream(o5, ref.cds5, strand) and _in_blocks(o3, ref.cdsp):
        return "uoORF"
    if not ref.end_nf and n_in == 0 and n_out > 0 and _in_blocks(o5, ref.cdsp) and _upstream(ref.cdsp3, o3, strand):
        return "doORF"
    if exonic and not ref.start_nf and _upstream(o3, ref.cds5, strand):
        return "uORF"
    if exonic and not ref.end_nf and _upstream(ref.cdsp3, o5, strand):
        return "dORF"
    return "other" if exonic else "intronic"


def classify_genomic(blocks, chrom, strand, index):
    """Return the orf_class_genomic label for one ORF (rules in the module docstring)."""
    orf = coalesce(blocks)
    refs = index.overlapping(chrom, strand, orf)
    if not refs:
        other = "-" if strand == "+" else "+"
        return "antisense" if index.overlapping(chrom, other, orf) else "intergenic"
    orf_spliced = Spliced(orf, strand)
    touches = any(r.coding and overlap_bases(orf, r.cdsp) > 0 for r in refs)
    best = None
    for ref in refs:
        cls = _classify_against(orf, orf_spliced, strand, ref, touches)
        if best is None or _GENOMIC_RANK[cls] < _GENOMIC_RANK[best]:
            best = cls
    return best


# ----------------------------------------------------------------------------
# ORF-type classification
#
# Every caller's ORF-type vocabulary is a closed enum, so tokens are matched
# exactly (casefolded) rather than by substring. Substring matching mis-fired
# on the overlap forms, because "uorf" is a substring of "overlap_uorf".
#
# No key may contain a colon: classify() matches only the part before one.
# ----------------------------------------------------------------------------

CLASS_TOKENS = {
    # RiboCode detectORF.classfy_orf
    "ribocode": {
        "annotated": "canonical_cds",
        "ccds": "canonical_cds",
        "uorf": "uORF",
        "dorf": "dORF",
        "overlap_uorf": "uoORF",
        "overlap_dorf": "doORF",
        "internal": "intORF",
        "novel": "novel_u",
        "intergenic": "novel_u",
    },
    # Ribo-TISH predict.TIS_types. 5'UTR conflates uORF with uoORF and
    # 3'UTR conflates dORF with doORF; tisType() only tests the start
    # position, so the overlap forms are not recoverable here.
    "ribotish": {
        "annotated": "canonical_cds",
        "truncated": "canonical_cds",
        "extended": "canonical_cds",
        "5'utr": "uORF",
        "uorf": "uORF",
        "3'utr": "dORF",
        "dorf": "dORF",
        "internal": "intORF",
        "novel": "novel_u",
        "intergenic": "novel_u",
    },
    # ribotricer prepare_orfs.check_orf_type. `internal` is that function's
    # terminal fall-through rather than a positive out-of-frame call, so it
    # stays `other`: mapping it to intORF would assert a frame relationship
    # ribotricer never tested.
    "ribotricer": {
        "annotated": "canonical_cds",
        "ccds": "canonical_cds",
        "uorf": "uORF",
        "super_uorf": "uORF",
        "overlap_uorf": "uoORF",
        "dorf": "dORF",
        "super_dorf": "dORF",
        "overlap_dorf": "doORF",
        "internal": "other",
        "novel": "novel_u",
        "intergenic": "novel_u",
    },
    # Rp-Bp label-orfs display names, plus the defaults.orf_type_name_map keys.
    "rpbp": {
        "cds": "canonical_cds",
        "altcds": "canonical_cds",
        "intorf": "intORF",
        "uoorf": "uoORF",
        "doorf": "doORF",
        "ncorf": "novel_u",
        "overlap": "other",
        "suspect": "other",
        "canonical": "canonical_cds",
        "canonical_variant": "canonical_cds",
        "noncoding": "novel_u",
        "annotated": "canonical_cds",
        "five_prime": "uORF",
        "uorf": "uORF",
        "five_prime_overlap": "uoORF",
        "three_prime": "dORF",
        "dorf": "dORF",
        "three_prime_overlap": "doORF",
        "internal": "intORF",
        "novel": "novel_u",
        "intergenic": "novel_u",
    },
    # PRICE PriceOrfType. The enum has no doORF. `orphan` is both the
    # not-transcript-consistent label and the final fall-through, so it maps
    # to novel_u; `intronic` has no positional equivalent and stays `other`.
    "price": {
        "cds": "canonical_cds",
        "ext": "canonical_cds",
        "trunc": "canonical_cds",
        "variant": "canonical_cds",
        "uorf": "uORF",
        "uoorf": "uoORF",
        "dorf": "dORF",
        "iorf": "intORF",
        "ncrna": "novel_u",
        "intronic": "other",
        "orphan": "novel_u",
    },
}


def classify(caller, orf_type):
    """Map a caller's native ORF-type token to the harmonised class.

    Only the part before the first colon is matched; the full token survives in
    `orf_type_native`.

    Returns (orf_class, matched); `matched` is False when a non-empty token's
    location matched no entry, so unmapped labels can be counted rather than
    silently absorbed into `other`.
    """
    if not orf_type:
        return "other", True
    location = orf_type.split(":", 1)[0]
    cls = CLASS_TOKENS[caller].get(location.strip().casefold())
    if cls is None:
        return "other", False
    return cls, True


# ----------------------------------------------------------------------------
# Per-caller parsers
#
# Each parser receives (path, transcripts, fields) where `fields` is a dict
# of resolved column-name chains for this caller. Returns a list of ORF dicts
# plus a `resolved` dict recording the column actually read for each field
# (for provenance reporting).
# ----------------------------------------------------------------------------


def parse_ribocode(path, transcripts, fields):
    resolved = {"score": "", "orf_type": "", "length": ""}
    rows = []
    if not path.exists() or path.stat().st_size == 0:
        return rows, resolved
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\\t")
        if reader.fieldnames is None:
            return rows, resolved
        for row in reader:
            tid = row.get("transcript_id") or row.get("Transcript_id") or ""
            gid = row.get("gene_id") or row.get("Gene_id") or ""
            chrom = row.get("chrom") or row.get("Chrom") or ""
            strand = row.get("strand") or row.get("Strand") or "+"
            try:
                t_start_1 = int(row.get("ORF_tstart") or row.get("ORF_Tstart") or 0)
                t_stop_1 = int(row.get("ORF_tstop") or row.get("ORF_Tstop") or 0)
            except ValueError:
                continue

            aa_len = aa_from_length(row, fields, resolved)
            orf_type = pick(row, fields, resolved, "orf_type") or ""

            score_raw = pick(row, fields, resolved, "score")
            try:
                pval = float(score_raw) if score_raw else 1.0
                bed_score = clamp1000((1.0 - pval) * 1000)
            except (TypeError, ValueError):
                pval = float("nan")
                bed_score = 0

            tx = transcripts.get(tid)
            blocks = []
            span_fallback = False
            if tx is not None and t_stop_1 >= t_start_1 > 0:
                blocks = transcript_to_genomic_blocks(tx, t_start_1 - 1, t_stop_1)
                if not chrom:
                    chrom = tx.chrom
                if strand not in ("+", "-"):
                    strand = tx.strand
            if not blocks:
                g_start = row.get("ORF_gstart") or row.get("ORF_genomic_start") or ""
                g_stop = row.get("ORF_gstop") or row.get("ORF_genomic_stop") or ""
                try:
                    g_start_i = int(g_start)
                    g_stop_i = int(g_stop)
                    if g_stop_i < g_start_i:
                        g_start_i, g_stop_i = g_stop_i, g_start_i
                    blocks = [(g_start_i - 1, g_stop_i)]
                    span_fallback = True
                except (TypeError, ValueError):
                    continue

            orf_id_raw = row.get("ORF_ID") or f"ribocode|{tid}|{t_start_1}-{t_stop_1}"
            rows.append(
                {
                    "orf_id": f"ribocode|{orf_id_raw}",
                    "transcript_id": tid,
                    "gene_id": gid,
                    "chrom": chrom,
                    "strand": strand,
                    "aa_length": aa_len,
                    "orf_type": orf_type,
                    "raw_score": pval if not math.isnan(pval) else "",
                    "bed_score": bed_score,
                    "blocks": blocks,
                    "span_fallback": span_fallback,
                }
            )
    return rows, resolved


_RIBOTISH_GENPOS_RE = re.compile(r"^([^:]+):(\\d+)-(\\d+):([+\\-])\$")


def _parse_ribotish_genpos(s):
    if not s:
        return None
    m = _RIBOTISH_GENPOS_RE.match(s.strip())
    if not m:
        return None
    # GenomePos is 0-based half-open (BED-style).
    return m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)


def parse_ribotish(path, transcripts, fields):
    resolved = {"score": "", "orf_type": "", "aa_length": ""}
    rows = []
    if not path.exists() or path.stat().st_size == 0:
        return rows, resolved
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\\t")
        for row in reader:
            tid = row.get("Tid", "") or ""
            gid = row.get("Gid", "") or (transcripts[tid].gene_id if tid in transcripts else "")

            aa_raw = pick(row, fields, resolved, "aa_length")
            try:
                aa_len = int(aa_raw) if aa_raw else 0
            except (TypeError, ValueError):
                aa_len = 0

            orf_type = pick(row, fields, resolved, "orf_type") or ""

            score_raw = pick(row, fields, resolved, "score")
            try:
                pval = float(score_raw) if score_raw else float("nan")
            except (TypeError, ValueError):
                pval = float("nan")
            bed_score = clamp1000((1.0 - pval) * 1000) if not math.isnan(pval) else 0

            gp = _parse_ribotish_genpos(row.get("GenomePos", ""))
            if gp is None:
                continue
            chrom, start, end, strand = gp

            # ribotish predict reports one genomic span (GenomePos), not
            # per-exon blocks, so the exon structure is recovered by
            # intersecting that span with the transcript's exons.
            tx = transcripts.get(tid)
            blocks = []
            if tx is not None:
                blocks = [(max(start, gs), min(end, ge)) for gs, ge in tx.exons if min(end, ge) > max(start, gs)]
            span_fallback = not blocks
            if span_fallback:
                blocks = [(start, end)]

            rows.append(
                {
                    "orf_id": f"ribotish|{tid}|{chrom}:{blocks[0][0]}-{blocks[-1][1]}:{strand}",
                    "transcript_id": tid,
                    "gene_id": gid,
                    "chrom": chrom,
                    "strand": strand,
                    "aa_length": aa_len,
                    "orf_type": orf_type,
                    "raw_score": pval if not math.isnan(pval) else "",
                    "bed_score": bed_score,
                    "blocks": blocks,
                    "span_fallback": span_fallback,
                }
            )
    return rows, resolved


def _ribotricer_span_from_id(orf_id):
    if not orf_id:
        return None
    parts = orf_id.rsplit("_", 3)
    if len(parts) != 4:
        return None
    try:
        gstart = int(parts[1])
        gend = int(parts[2])
    except ValueError:
        return None
    if gend < gstart:
        gstart, gend = gend, gstart
    return (gstart - 1, gend)


def _ribotricer_blocks_from_id(orf_id, transcripts):
    """Return (blocks, span_fallback) for a ribotricer ORF id."""
    span = _ribotricer_span_from_id(orf_id)
    if span is None:
        return [], False
    gstart_0, gend_excl = span
    tid = orf_id.rsplit("_", 3)[0] if orf_id.count("_") >= 3 else ""
    tx = transcripts.get(tid)
    if tx is not None and tx.exons:
        blocks = []
        for ex_gs, ex_ge in tx.exons:
            lo = max(gstart_0, ex_gs)
            hi = min(gend_excl, ex_ge)
            if hi > lo:
                blocks.append((lo, hi))
        if blocks:
            return blocks, False
    return [(gstart_0, gend_excl)], True


def parse_ribotricer(path, transcripts, fields):
    resolved = {"score": "", "orf_type": "", "length": ""}
    rows = []
    if not path.exists() or path.stat().st_size == 0:
        return rows, resolved
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\\t")
        if reader.fieldnames is None:
            return rows, resolved
        for row in reader:
            status = (row.get("status") or "").lower()
            if status and status != "translating":
                continue
            orf_id_raw = row.get("ORF_ID") or ""
            tid = row.get("transcript_id") or ""
            gid = row.get("gene_id") or ""
            chrom = row.get("chrom") or ""
            strand = row.get("strand") or "+"

            aa_len = aa_from_length(row, fields, resolved)
            orf_type = pick(row, fields, resolved, "orf_type") or ""

            score_raw = pick(row, fields, resolved, "score")
            try:
                pscore = float(score_raw) if score_raw else 0.0
                bed_score = clamp1000(pscore * 1000)
            except (TypeError, ValueError):
                bed_score = 0

            blocks = parse_intervals(row.get("coordinate") or "", seps=("-",))
            span_fallback = False
            if not blocks:
                blocks, span_fallback = _ribotricer_blocks_from_id(orf_id_raw, transcripts)
            if not blocks:
                continue

            rows.append(
                {
                    "orf_id": f"ribotricer|{orf_id_raw}",
                    "transcript_id": tid,
                    "gene_id": gid,
                    "chrom": chrom,
                    "strand": strand,
                    "aa_length": aa_len,
                    "orf_type": orf_type,
                    "raw_score": score_raw if score_raw else "",
                    "bed_score": bed_score,
                    "blocks": blocks,
                    "span_fallback": span_fallback,
                }
            )
    return rows, resolved


def load_rpbp_labels(path, wanted_ids, label_column):
    """Return {id: label} for `wanted_ids` from Rp-Bp's orfs-labels table.

    The header puts a `#` before every column name; columns are found by name.
    """
    with open_text(path) as fh:
        header = fh.readline().rstrip("\\n").split("\\t")
        cols = [c[1:] if c.startswith("#") else c for c in header]
        missing = [c for c in ("id", label_column) if c not in cols]
        if missing:
            sys.exit(f"orfnormalise: Rp-Bp labels file {path.name} has no column(s) {missing}")
        i_id = cols.index("id")
        i_label = cols.index(label_column)
        labels = {}
        for line in fh:
            parts = line.rstrip("\\n").split("\\t")
            if len(parts) <= max(i_id, i_label) or parts[i_id] not in wanted_ids:
                continue
            orf_id, label = parts[i_id], parts[i_label].strip()
            if orf_id in labels and labels[orf_id] != label:
                sys.exit(
                    f"orfnormalise: Rp-Bp labels file {path.name} gives ORF {orf_id} "
                    f"two labels ({labels[orf_id]!r}, {label!r})"
                )
            labels[orf_id] = label
    # label-orfs leaves an ORF that matches no rule empty.
    unlabelled = sorted(i for i in wanted_ids if labels.get(i, "").casefold() in ("", "nan"))
    if unlabelled:
        sys.exit(
            f"orfnormalise: {len(unlabelled)} Rp-Bp ORF(s) have no label in {path.name}, "
            f"e.g. {', '.join(unlabelled[:5])}"
        )
    return labels


def parse_rpbp(path, transcripts, fields):
    """Rp-Bp's predicted-orfs BED extends BED12 with metric columns. The
    file ships with a `#`-prefixed header line; we strip comment lines and
    bind RPBP_COLUMNS as the fieldnames for csv.DictReader so users can
    reference columns by name (e.g. --score-field bayes_factor_var).
    """
    resolved = {"score": "", "length": "", "orf_type": "", "rpbp_labels": ""}
    rows = []
    names = []
    if not path.exists() or path.stat().st_size == 0:
        return rows, resolved
    with open_text(path) as fh:
        lines = (line for line in fh if line and not line.startswith("#"))
        reader = csv.DictReader(lines, fieldnames=RPBP_COLUMNS, delimiter="\\t")
        for row in reader:
            chrom = row.get("seqname", "")
            try:
                start = int(row.get("start") or 0)
            except ValueError:
                continue
            name = row.get("id", "")
            strand = row.get("strand", "+") if row.get("strand") in ("+", "-") else "+"
            try:
                block_count = int(row.get("num_exons") or 0)
                block_sizes = [int(x) for x in (row.get("exon_lengths") or "").rstrip(",").split(",") if x]
                block_starts = [
                    int(x) for x in (row.get("exon_genomic_relative_starts") or "").rstrip(",").split(",") if x
                ]
            except ValueError:
                continue
            if not block_sizes or len(block_sizes) != block_count:
                continue
            blocks = [(start + bs, start + bs + sz) for bs, sz in zip(block_starts, block_sizes)]
            blocks.sort()

            aa_len = aa_from_length(row, fields, resolved)

            score_raw = pick(row, fields, resolved, "score")
            try:
                score_val = float(score_raw) if score_raw else float("nan")
            except (TypeError, ValueError):
                score_val = float("nan")
            bed_score = clamp1000(min(score_val, 30.0) * 1000.0 / 30.0) if not math.isnan(score_val) else 0

            tid = name.rsplit("_", 1)[0] if "_" in name else name
            gid = transcripts[tid].gene_id if tid in transcripts else ""

            rows.append(
                {
                    "orf_id": f"rpbp|{name}",
                    "transcript_id": tid,
                    "gene_id": gid,
                    "chrom": chrom,
                    "strand": strand,
                    "aa_length": aa_len,
                    "orf_type": "",
                    "raw_score": score_val if not math.isnan(score_val) else "",
                    "bed_score": bed_score,
                    "blocks": blocks,
                }
            )
            names.append(name)
    if rows:
        if not ORF_LABELS:
            sys.exit("orfnormalise: caller rpbp needs the orfs-labels file from rpbp/preparegenome")
        label_column = fields["orf_type"][0]
        labels = load_rpbp_labels(Path(ORF_LABELS), set(names), label_column)
        for row, name in zip(rows, names):
            row["orf_type"] = labels[name]
        resolved["orf_type"] = label_column
        resolved["rpbp_labels"] = Path(ORF_LABELS).name
    return rows, resolved


_PRICE_LOCATION_RE = re.compile(r"^(?P<chrom>.+?)(?P<strand>[+-]):(?P<blocks>.+)\$")


def _parse_price_location(loc):
    if not loc:
        return "", "+", []
    m = _PRICE_LOCATION_RE.match(loc.strip())
    if not m:
        return "", "+", []
    blocks = []
    for tok in m.group("blocks").split("|"):
        tok = tok.strip()
        if not tok or "-" not in tok:
            continue
        a, b = tok.split("-", 1)
        try:
            start = int(a)
            end = int(b)
        except ValueError:
            continue
        if end < start:
            start, end = end, start
        blocks.append((start, end))
    blocks.sort()
    return m.group("chrom"), m.group("strand"), blocks


def _price_score_from_p(p):
    if p is None or p <= 0:
        return 1000
    if p >= 1:
        return 0
    return clamp1000(min(-math.log10(p) * 100, 1000))


def _price_transcript_id(orf_id_raw, orf_type):
    """Recover the transcript id from PRICE's `Id` column.

    PRICE builds `Id` as `<transcript_id>_<orf_type>_<n>` (an increasing
    counter within the transcript). The split anchors on the row's own
    `orf_type` value so transcript ids that themselves contain underscores
    (true for some non-Ensembl annotations) survive intact.
    """
    if orf_type:
        m = re.match(r"^(.+)_" + re.escape(orf_type) + r"_\\d+\$", orf_id_raw)
        if m:
            return m.group(1)
    parts = orf_id_raw.rsplit("_", 2)
    if len(parts) == 3 and parts[2].isdigit():
        return parts[0]
    return orf_id_raw.split("_", 1)[0]


def parse_price(path, transcripts, fields):
    resolved = {"score": "", "orf_type": ""}
    rows = []
    if not path.exists() or path.stat().st_size == 0:
        return rows, resolved
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\\t")
        if reader.fieldnames is None:
            return rows, resolved
        for row in reader:
            orf_id_raw = (row.get("Id") or "").strip()
            if not orf_id_raw:
                continue
            chrom, strand, blocks = _parse_price_location(row.get("Location") or "")
            if not blocks:
                continue

            orf_type = (pick(row, fields, resolved, "orf_type") or "").strip()

            tid = _price_transcript_id(orf_id_raw, orf_type)
            t = transcripts.get(tid)
            if t is not None:
                gid = t.gene_id
            else:
                # PRICE's `Gene` column concatenates every gene overlapping the
                # ORF's genomic span with an underscore, so this fallback value
                # may itself be a multi-gene string; passed through as-is,
                # downstream joins against a single-gene matrix won't match it.
                gid = (row.get("Gene") or "").strip()

            length_nt = sum(b[1] - b[0] for b in blocks)
            aa_len = max(0, (length_nt - 3) // 3) if length_nt > 0 else 0

            score_raw = pick(row, fields, resolved, "score")
            try:
                pval = float(score_raw) if score_raw else None
            except (TypeError, ValueError):
                pval = None
            bed_score = _price_score_from_p(pval)

            rows.append(
                {
                    "orf_id": f"price|{orf_id_raw}",
                    "transcript_id": tid,
                    "gene_id": gid,
                    "chrom": chrom,
                    "strand": strand,
                    "aa_length": aa_len,
                    "orf_type": orf_type,
                    "raw_score": pval if pval is not None else "",
                    "bed_score": bed_score,
                    "blocks": blocks,
                }
            )
    return rows, resolved


PARSERS = {
    "ribocode": parse_ribocode,
    "ribotish": parse_ribotish,
    "ribotricer": parse_ribotricer,
    "rpbp": parse_rpbp,
    "price": parse_price,
}


# ----------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------


def write_versions():
    with open("versions.yml", "w") as fh:
        yaml.safe_dump(
            {"${task.process}": {"python": platform.python_version(), "pyyaml": yaml.__version__}},
            fh,
            default_flow_style=False,
            sort_keys=False,
        )


def warn(msg):
    print(f"orfnormalise: warning: {msg}", file=sys.stderr)


def genomic_setup(rows, transcripts, summary, noncoding, novel_attribute):
    """Apply the GTF guards in order; return (ReferenceIndex or None, provenance counts)."""
    genomic = {
        "novel_attribute": novel_attribute,
        "noncoding_biotypes": ",".join(sorted(noncoding)) or "none",
        "gtf_marked": summary.n_marked,
        "gtf_unmarked": summary.n_unmarked,
        "genomic_missing_chrom_rows": 0,
        "genomic_span_fallback_rows": 0,
        "genomic_strandless_rows": 0,
        "gtf_orphan_exons": summary.n_orphan_unmarked,
        "gtf_cds_without_biotype": summary.n_cds_without_biotype,
        "gtf_phase_dot": summary.n_phase_dot,
    }
    if not rows:
        return None, genomic
    if not transcripts:
        warn("the GTF has no transcripts; orf_class_genomic and gffcompare_class_code are empty")
        return None, genomic
    if summary.n_unmarked == 0:
        sys.exit(
            f"orfnormalise: no reference transcripts: every GTF transcript carries the {novel_attribute} marker; check --novel-attribute or whether the reference GTF already carries it"
        )
    orf_chroms = {r["chrom"] for r in rows}
    if not orf_chroms & summary.chromosomes:
        sys.exit(
            f"orfnormalise: no ORF chromosome ({', '.join(sorted(orf_chroms)[:5])}) appears in the GTF; check chromosome naming"
        )
    missing = sorted(orf_chroms - summary.chromosomes)
    if missing:
        warn(f"ORF chromosome(s) absent from the GTF: {', '.join(missing[:10])}")
    refs = [tx for tx in transcripts.values() if not tx.novel_code]
    if not any(tx.cds and tx.biotype not in noncoding for tx in refs):
        warn("no coding reference transcripts in the GTF; CDS-based classes cannot occur")
    if noncoding and summary.n_cds_without_biotype:
        warn(
            f"{summary.n_cds_without_biotype} reference CDS transcript(s) have no transcript_biotype/transcript_type; counted as coding"
        )
    if summary.has_transcript_rows and summary.n_orphan_unmarked:
        warn(f"{summary.n_orphan_unmarked} reference transcript(s) have exon rows but no transcript row")
    if summary.n_phase_dot:
        warn(f"{summary.n_phase_dot} reference transcript(s) have phase '.' on their 5' CDS row; read as 0")
    return ReferenceIndex(transcripts, noncoding), genomic


def main():
    if CALLER not in PARSERS:
        sys.exit(f"orfnormalise: unknown caller='{CALLER}'; expected one of {sorted(PARSERS)}")

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score-field", default=None)
    parser.add_argument("--orf-type-field", default=None)
    parser.add_argument("--length-field", default=None)
    parser.add_argument("--aa-length-field", default=None)
    parser.add_argument("--novel-attribute", default="class_code")
    parser.add_argument("--noncoding-biotypes", default="nonsense_mediated_decay,non_stop_decay")
    parser.add_argument(
        "--smorf-max-aa",
        type=int,
        default=100,
        help="Maximum aa_length flagged as a small ORF in `is_smorf` (default: 100)",
    )
    args = parser.parse_args(shlex.split("${args}"))
    if args.smorf_max_aa < 1:
        sys.exit(f"orfnormalise: --smorf-max-aa must be >= 1, got {args.smorf_max_aa}")

    fields = {
        "score": _resolve_chain(CALLER, "score", args.score_field),
        "orf_type": _resolve_chain(CALLER, "orf_type", args.orf_type_field),
        "length": _resolve_chain(CALLER, "length", args.length_field),
        "aa_length": _resolve_chain(CALLER, "aa_length", args.aa_length_field),
    }

    noncoding = {b.strip() for b in args.noncoding_biotypes.split(",") if b.strip()}
    transcripts, gtf_summary = load_transcripts(GTF, args.novel_attribute)
    parser_view = {tid: tx for tid, tx in transcripts.items() if tx.exons}
    rows, resolved_columns = PARSERS[CALLER](INPUT, parser_view, fields)
    index, genomic = genomic_setup(rows, transcripts, gtf_summary, noncoding, args.novel_attribute)

    bed_lines = []
    tsv_rows = []
    seen = set()
    unmapped = defaultdict(int)

    for r in rows:
        orf_id = r["orf_id"]
        if orf_id in seen:
            continue
        seen.add(orf_id)
        orf_type_native = (r["orf_type"] or "").strip()
        orf_class, matched = classify(CALLER, orf_type_native)
        if not matched:
            unmapped[orf_type_native] += 1
        aa_length = int(r["aa_length"])
        blocks = r["blocks"]
        orf_class_genomic = gffcompare_class_code = ""
        if index is not None:
            if r["chrom"] not in gtf_summary.chromosomes:
                genomic["genomic_missing_chrom_rows"] += 1
            elif r.get("span_fallback"):
                genomic["genomic_span_fallback_rows"] += 1
            elif r["strand"] in ("+", "-"):
                orf_class_genomic = classify_genomic(blocks, r["chrom"], r["strand"], index)
                tx = transcripts.get(r["transcript_id"])
                gffcompare_class_code = tx.novel_code if tx is not None else ""
            else:
                genomic["genomic_strandless_rows"] += 1
        bed_lines.append(emit_bed12(r["chrom"], blocks, orf_id, int(r["bed_score"]), r["strand"]))
        tsv_rows.append(
            emit_tsv_row(
                orf_id=orf_id,
                caller=CALLER,
                sample_id=SAMPLE_ID,
                chrom=r["chrom"],
                start=blocks[0][0],
                end=blocks[-1][1],
                strand=r["strand"],
                gene_id=r["gene_id"],
                transcript_id=r["transcript_id"],
                orf_class=orf_class,
                aa_length=aa_length,
                score=r["raw_score"],
                orf_type_native=orf_type_native,
                is_smorf=0 < aa_length <= args.smorf_max_aa,
                orf_class_genomic=orf_class_genomic,
                gffcompare_class_code=gffcompare_class_code,
            )
        )

    # An unmapped token would fall through to `other` and pick the wrong merge strategy.
    if unmapped:
        details = ", ".join(f"{token!r} ({count})" for token, count in sorted(unmapped.items()))
        sys.exit(f"orfnormalise: unmapped ORF type value(s) for caller '{CALLER}': {details}")

    for key, what in (
        ("genomic_missing_chrom_rows", "on a chromosome absent from the GTF"),
        ("genomic_span_fallback_rows", "without exon blocks on their transcript"),
        ("genomic_strandless_rows", "without a strand"),
    ):
        if genomic.get(key):
            warn(f"{genomic[key]} ORF(s) {what} have no orf_class_genomic")
    write_outputs(OUT_BED, OUT_TSV, bed_lines, tsv_rows, resolved_columns, unmapped, args.smorf_max_aa, genomic)
    write_versions()


main()
