#!/usr/bin/env python3
"""Per-gene coverage report from sambamba output (congenital myopathy / CMD panel).

Requires: Python 3.9+, pandas >= 2.1, numpy (tested on Python 3.9, 3.10 and 3.12).

Input: sambamba depth output, which is a BED-derived table (columns 1-3 are the
BED chrom, start, end; here columns 1-6 are BED6 and the rest are coverage
statistics). Columns 1-3 are read by POSITION because BED defines them, so the
header names do not matter (this file uses chromosome/StartPosition/EndPosition,
native sambamba uses chrom/chromStart/chromEnd). The gene column is found by the
name 'GeneSymbol;Accession' (column 7 if the header has no such name) and the
coverage column by the name percentage<T>.
Coordinates are reported as in the file: BED-style, 0-based start, end exclusive
(add 1 to the start for IGV or UCSC). Rows delimited by spaces, padded or with
trailing tabs are accepted (with a note in the report); a byte-order mark and
BED 'track', 'browser' and '#' lines are ignored. A file with several
sampleName values is refused, because it would merge samples.

Usage:
    python coverage_report.py \
        --input  NGS148_34_139558_CB_CMCMD_S33_R1_001.sambamba_output.txt \
        --genelist panel_genes.txt --threshold 30 --output report.txt

AGGREGATION STRATEGY (exon -> gene)
    A gene passes only if EVERY exon has percentage<T> == 100, i.e. the gene's
    value is the MINIMUM over its exons. The panel requirement is that every
    coding base is covered at >= T reads, so a single exon below 100% is a
    failure no matter how well the other exons do. Exons are de-duplicated on
    (chrom, start, end) first, so a gene with several transcript accessions
    (TTN here) is one gene and shared exons are not counted twice.

MINIMUM vs WEIGHTED MEAN (Part B, item 9)
    A length-weighted mean of percentage<T> is the fraction of all the gene's
    bases that reach T. It is a fine summary of how a gene did overall, but it
    dilutes local failures: in this sample SELENON has one exon at 49.3% yet a
    weighted mean of 94.9%, and BIN1 has one exon at 99.9% and a weighted mean
    of 99.995%. Any "pass if mean >= X%" rule would let both through, and
    missing even one coding exon can hide a pathogenic variant. The minimum
    cannot hide anything, and it points at the exon to follow up (manual
    review, orthogonal assay or Sanger). The cost is that it is strict and
    flags genes with a single marginal exon, which is the safe direction for a
    diagnostic test. (A weighted mean would need End - Start as the weight. The
    'Size' column is not an exon length, see read_rows.)
"""
from __future__ import annotations

import argparse
import logging
import re
import sys
from collections import namedtuple
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger("coverage_report")

PASS_PERCENT = 100.0
STATUS_ORDER = {"MISSING": 0, "FAIL": 1, "INCOMPLETE": 2, "PASS": 3}
RAW_COLUMNS = ["line", "raw", "chrom", "start", "end", "gene_field", "pct", "mean", "sample"]
EXON_KEY = ["gene", "chrom", "start", "end"]
EXON_COLUMNS = EXON_KEY + ["pct", "mean_cov", "accessions", "locus", "chrom_rank"]

Loaded = namedtuple("Loaded", "exons unassessable skipped")
Summary = namedtuple("Summary", "results failing unassessable off_panel")


def shorten(line):
    return line[:80].replace("\t", " ")


def split_gene_field(raw):
    """Series of 'TTN;NM_003319.4' -> (gene, accession) Series. Blank or '.' genes become ''."""
    parts = raw.str.partition(";")
    gene = parts[0].str.strip()
    return gene.where(gene != ".", ""), parts[2].str.strip()


def parse_header(line, threshold):
    """Return (number of columns, {role: position}). The header separates some names
    with spaces instead of tabs, so it is split on any whitespace (12 names = 12
    data columns)."""
    names = line.lstrip("#").split()
    if not line.startswith("#") and "GeneSymbol;Accession" not in names:
        raise ValueError("first line is not a sambamba header line ('#' followed by column "
                         "names); this script reads sambamba coverage output, not a plain BED file")
    pct_name = f"percentage{threshold}"
    if pct_name not in names:
        offered = [n for n in names if n.startswith("percentage")] or ["none"]
        raise ValueError(f"header lacks column {pct_name!r}; "
                         f"coverage columns in this file: {offered}")
    # BED columns 1-3 are chrom, start, end by definition, so they are taken by
    # position. Warn if their header names look unlike any BED naming.
    usual = [{"chrom", "chromosome", "chr"}, {"chromstart", "start", "startposition"},
             {"chromend", "end", "endposition"}]
    if any(n.lower() not in u for n, u in zip(names[:3], usual)):
        log.warning("header names %s for columns 1-3 are not the usual BED names; "
                    "using them as chrom, start, end by position", names[:3])
    if "GeneSymbol;Accession" in names:
        gene_col = names.index("GeneSymbol;Accession")
    else:
        gene_col = 6
        log.warning("header has no 'GeneSymbol;Accession' column; using column 7")
    if gene_col >= len(names):
        raise ValueError("header has fewer than 7 columns, so there is no gene column")
    cols = {"chrom": 0, "start": 1, "end": 2, "gene_field": gene_col, "pct": names.index(pct_name)}
    for role, name in (("mean", "meanCoverage"), ("sample", "sampleName")):
        cols[role] = names.index(name) if name in names else None
    return len(names), cols


def read_rows(path, threshold):
    """Raw text table (one row per data line, line numbers kept) plus skipped-row notes."""
    # The 'Size' column is deliberately never read: it is constant per transcript
    # (not per exon), equals End - Start in 1 of 2132 rows and does not equal the
    # summed exon length either, so it is not a usable exon length.
    # Lines are split by hand because pd.read_csv silently pads short rows and
    # skips long ones, which would hide malformed rows and lose line numbers.
    records, skipped = [], []
    wrong_shape = respaced = 0
    with open(path, encoding="utf-8-sig") as fh:
        n_fields, cols = parse_header(fh.readline(), threshold)
        pick = [cols[k] for k in ("chrom", "start", "end", "gene_field", "pct", "mean", "sample")]
        for lineno, line in enumerate(fh, start=2):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue    # blank lines and BED metadata (comments, repeated headers)
            fields = line.split("\t")
            if len(fields) != n_fields:
                # Not tab-delimited (spaces, padding, doubled or trailing tabs). No
                # sambamba field contains whitespace, so accept the row only if
                # splitting on whitespace gives exactly the expected column count.
                # A row with an empty field gives fewer, so it is still rejected
                # instead of having its columns shifted.
                tokens = line.split()
                if len(tokens) != n_fields:
                    wrong_shape += 1
                    skipped.append((lineno, f"line {lineno}: skipped (expected {n_fields} "
                                            f"fields, found {len(fields)}): {shorten(line)}"))
                    continue
                fields = tokens
                respaced += 1
            records.append([lineno, line] + [fields[i].strip() if i is not None else ""
                                             for i in pick])
    if wrong_shape and not records:
        raise ValueError(f"none of the {wrong_shape} data rows has the {n_fields} columns named "
                         "in the header, split on tabs or on whitespace; is this a sambamba "
                         "output file?")
    samples = sorted({rec[-1] for rec in records if rec[-1]})
    if len(samples) > 1:
        raise ValueError(f"the file has {len(samples)} different sampleName values "
                         f"({', '.join(samples[:4])}); this script reports one sample per "
                         "file and would merge them, so split the file first")
    if respaced:
        skipped.append((0, f"{respaced} row(s) were not tab-delimited and were split on "
                           "whitespace instead"))
    return pd.DataFrame(records, columns=RAW_COLUMNS), skipped


def first_problem(checks, n):
    """For each of n rows, the text of the first check that flags it ('' = row is fine)."""
    reason = np.full(n, "", dtype=object)
    for mask, text in checks:
        hit = np.asarray(mask, dtype=bool) & (reason == "")
        reason[hit] = np.broadcast_to(np.asarray(text, dtype=object), (n,))[hit]
    return reason


def validate(raw):
    """Split the raw table into usable rows, skipped-row notes and unassessable exons."""
    gene, accession = split_gene_field(raw["gene_field"])
    start = pd.to_numeric(raw["start"], errors="coerce")
    end = pd.to_numeric(raw["end"], errors="coerce")
    integers = raw["start"].str.fullmatch(r"[+-]?\d+") & raw["end"].str.fullmatch(r"[+-]?\d+")
    pct = pd.to_numeric(raw["pct"], errors="coerce")
    # to_numeric turns 'NA' and 'nan' into NaN, but 'inf' stays inf, and an
    # out-of-range value would slip past every later comparison (nan < 100 is
    # False, so a nan exon would look like a PASS). Check all of it here.
    non_numeric = pct.isna() & (raw["pct"].str.lower() != "nan")
    out_of_range = ~np.isfinite(pct) | (pct < 0) | (pct > 100)
    reason = first_problem([
        (gene == "", "missing gene symbol"),
        (raw["chrom"] == "", "missing chromosome"),
        (~integers, "non-integer start/end"),
        ((start < 0) | (end <= start), "invalid interval (start < 0 or end <= start)"),
        (non_numeric, "non-numeric coverage percentage " + raw["pct"].map(repr)),
        (out_of_range, "coverage percentage " + raw["pct"].map(repr) + " is not a number in 0-100"),
    ], len(raw))
    bad_rows = reason != ""
    bad = raw[bad_rows].assign(reason=reason[bad_rows], gene=gene[bad_rows])
    skipped = [(r.line, f"line {r.line}: skipped ({r.reason}): {shorten(r.raw)}")
               for r in bad.itertuples()]
    # A bad row with a readable gene symbol is not harmless: that exon's coverage
    # is unknown. Keep it so the gene can be marked INCOMPLETE instead of PASS.
    known = bad[bad["gene"] != ""]
    unassessable = pd.DataFrame({"gene": known["gene"],
                                 "locus": known["chrom"] + ":" + known["start"] + "-" + known["end"]})
    good = raw[~bad_rows].assign(gene=gene[~bad_rows], accession=accession[~bad_rows])
    good["start"] = start[~bad_rows].astype("int64")
    good["end"] = end[~bad_rows].astype("int64")
    good["pct"] = pct[~bad_rows].astype(float)
    mean = pd.to_numeric(good["mean"], errors="coerce")
    good["mean_cov"] = mean.where(np.isfinite(mean))
    return good, skipped, unassessable.drop_duplicates()


def chrom_rank(chrom):
    name = chrom[3:] if chrom.lower().startswith("chr") else chrom
    if name.isdigit():
        return int(name)
    return {"X": 23, "Y": 24, "M": 25, "MT": 25}.get(name.upper(), 99)


def collapse_exons(good):
    """One row per unique exon (gene, chrom, start, end), whatever the accession."""
    good = good.sort_values("pct", kind="mergesort")  # lowest coverage first
    grouped = good.groupby(EXON_KEY)
    spread = grouped["pct"].agg(["min", "max"])
    for (gene, chrom, start, end), row in spread[spread["min"] != spread["max"]].iterrows():
        log.warning("%s %s:%s-%s is listed more than once with different coverage "
                    "(%s vs %s); keeping the lower value", gene, chrom, start, end,
                    row["max"], row["min"])
    accessions = grouped["accession"].agg(lambda s: ",".join(sorted(set(s))))
    exons = good.drop_duplicates(EXON_KEY, keep="first").set_index(EXON_KEY)
    exons["accessions"] = accessions
    exons = exons.reset_index()
    exons["locus"] = (exons["chrom"] + ":" + exons["start"].astype(str)
                      + "-" + exons["end"].astype(str))
    exons["chrom_rank"] = exons["chrom"].map(chrom_rank)
    return exons[EXON_COLUMNS]


def load_sambamba(path, threshold):
    raw, skipped = read_rows(path, threshold)
    exons = pd.DataFrame(columns=EXON_COLUMNS)
    unassessable = pd.DataFrame(columns=["gene", "locus"])
    if not raw.empty:
        good, bad_notes, unassessable = validate(raw)
        skipped += bad_notes
        if not good.empty:
            exons = collapse_exons(good)
    messages = [text for _, text in sorted(skipped)]
    for text in messages:
        log.warning(text)
    return Loaded(exons, unassessable, messages)


def read_panel(path):
    genes = []
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            gene = line.split("#")[0].strip()
            if not gene:
                continue
            if gene in genes:
                log.warning("panel list: duplicate entry %s ignored", gene)
                continue
            genes.append(gene)
    if not genes:
        raise ValueError(f"no gene symbols found in {path}")
    return genes


def summarise(loaded, panel):
    """One result row per panel gene, plus the failing exons for the detail section."""
    panel = list(panel)
    on_panel = loaded.exons["gene"].isin(panel)
    off_panel = {g: int(n) for g, n in loaded.exons[~on_panel].groupby("gene").size().items()}
    exons = loaded.exons[on_panel]
    # An exon that failed to parse under one accession but parsed under another
    # (possible for TTN) is not unassessable after all.
    have = set(zip(exons["gene"], exons["locus"]))
    unas = loaded.unassessable
    keep = np.fromiter(((g, l) not in have and g in panel
                        for g, l in zip(unas["gene"], unas["locus"])), dtype=bool, count=len(unas))
    unas = unas.loc[keep]

    # AGGREGATION: the gene's value is the MINIMUM percentage<T> over its unique
    # exons, so a gene passes only if every exon is at 100%. A single short exon
    # below threshold therefore fails the whole gene. A mean, plain or weighted
    # by exon length, would dilute it: BIN1 has one exon at 99.9% but a weighted
    # mean of 99.995%. Exons are unique per (chrom, start, end), so extra
    # transcript accessions (TTN) do not double-count.
    failing = exons[exons["pct"] < PASS_PERCENT]
    # worst exon = lowest percentage; ties (e.g. many 0% exons) go to the lowest
    # mean coverage, then to the earliest genomic position, so the choice is stable
    worst = (exons.sort_values(["pct", "mean_cov", "chrom_rank", "chrom", "start"])
             .drop_duplicates("gene").set_index("gene"))
    index = pd.Index(panel, name="gene")
    results = pd.DataFrame({
        "exons": exons.groupby("gene").size().reindex(index, fill_value=0),
        "failing": failing.groupby("gene").size().reindex(index, fill_value=0),
        "unassessable": unas.groupby("gene").size().reindex(index, fill_value=0),
        "min_pct": worst["pct"].reindex(index).astype(float),
        "worst": worst["locus"].reindex(index),
    })
    results["total"] = results["exons"] + results["unassessable"]
    results["status"] = np.select(
        [results["total"] == 0, results["failing"] > 0, results["unassessable"] > 0],
        ["MISSING", "FAIL", "INCOMPLETE"], default="PASS")
    # INCOMPLETE means every exon we could measure is fine but at least one could
    # not be assessed. MinCoverage% and WorstExon always describe the same,
    # MEASURED exon ('-' if none was measurable); unassessable exons are listed
    # in their own section of the report and are never shown as the worst exon.
    return Summary(results.reset_index(), failing, unas, off_panel)


def sample_name(path):
    name = Path(path).name
    match = re.match(r"(NGS\d+_\d+)", name)
    return match.group(1) if match else re.split(r"[._]sambamba", Path(path).stem)[0]


def fmt(value):
    if value is None or pd.isna(value):
        return "-"
    text = f"{value:.4f}".rstrip("0").rstrip(".")
    if text == "100" and value < 100:
        text = f"{value:.10g}"      # never show a failing value as 100
    return text


def format_table(header, rows):
    widths = [max(len(str(c)) for c in col) for col in zip(header, *rows)]
    return "\n".join("  ".join(str(c).ljust(w) for c, w in zip(row, widths)).rstrip()
                     for row in [header, *rows])


def summary_lines(sample, threshold, panel_size, results):
    def count(status):
        return int((results["status"] == status).sum())

    n_below = len(results) - count("PASS")
    return (f"Sample {sample}: {n_below}/{panel_size} genes below {threshold}x threshold",
            f"({count('FAIL')} with exons below threshold, {count('MISSING')} MISSING, "
            f"{count('INCOMPLETE')} INCOMPLETE)")


def render_report(sample, input_name, threshold, panel_size, summary, skipped):
    results = summary.results
    out = [f"Coverage report for {sample} (input: {input_name})",
           f"Pass criterion: every exon has 100% of bases covered at >= {threshold}x", ""]
    out.extend(summary_lines(sample, threshold, panel_size, results))
    flagged = results[results["status"] != "PASS"].copy()
    flagged["order"] = flagged["status"].map(STATUS_ORDER)
    flagged = flagged.sort_values(["order", "gene"])
    if flagged.empty:
        out += ["", f"All {panel_size} panel genes pass."]
    else:
        rows = [[r.gene, r.total, r.failing, fmt(r.min_pct),
                 r.worst if isinstance(r.worst, str) else "-", r.status]
                for r in flagged.itertuples()]
        out += ["", format_table(["GeneSymbol", "TotalExons", "FailingExons", "MinCoverage%",
                                  "WorstExon(chr:start-end)", "Status"], rows)]
        failing_by_gene = {g: d.sort_values(["chrom_rank", "chrom", "start"])
                           for g, d in summary.failing.groupby("gene")}
        unassessable_by_gene = {g: sorted(d["locus"])
                                for g, d in summary.unassessable.groupby("gene")}
        detail = []
        for gene in flagged["gene"]:
            if gene in failing_by_gene:
                detail += [[gene, e.locus, fmt(e.pct), fmt(e.mean_cov), e.accessions]
                           for e in failing_by_gene[gene].itertuples()]
        if detail:
            out += ["", "Failing exon detail for follow-up (coordinates as in the input file, BED-style: "
                    "0-based start, end exclusive)",
                    format_table(["GeneSymbol", "Exon(chr:start-end)", f"Percentage{threshold}",
                                  "MeanCoverage", "Accession"], detail)]
        not_assessed = [[gene, locus] for gene in flagged["gene"]
                        for locus in unassessable_by_gene.get(gene, [])]
        if not_assessed:
            out += ["", "Exons that could not be assessed (coverage value missing or unusable). "
                        "MinCoverage% above covers measured exons only",
                    format_table(["GeneSymbol", "Exon(chr:start-end)"], not_assessed)]
    notes = [f"{n} exon(s) of {g}, which is not in the panel list, ignored"
             for g, n in sorted(summary.off_panel.items())] + skipped
    if notes:
        out += ["", "Data quality notes"] + [f"- {n}" for n in notes]
    return "\n".join(out) + "\n"


def parse_args(argv=None):
    def positive_int(text):
        value = int(text)
        if value <= 0:
            raise argparse.ArgumentTypeError("must be a positive integer")
        return value

    p = argparse.ArgumentParser(description="Per-gene NGS coverage report from sambamba output.")
    p.add_argument("--input", required=True, help="sambamba output file")
    p.add_argument("--genelist", required=True, help="panel gene list, one symbol per line")
    p.add_argument("--threshold", type=positive_int, default=30,
                   help="depth threshold; selects the percentage<T> column (default 30)")
    p.add_argument("--output", help="report file (default: print to stdout)")
    p.add_argument("--sample", help="sample name for the summary (default: taken from filename)")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):      # a character the terminal cannot show
            stream.reconfigure(errors="backslashreplace")   # is escaped, not a crash
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    try:
        panel = read_panel(args.genelist)
        loaded = load_sambamba(args.input, args.threshold)
    except (OSError, ValueError) as err:
        log.error("%s", err)
        return 2
    summary = summarise(loaded, panel)
    for gene, n in sorted(summary.off_panel.items()):
        log.warning("%s has %d exon row(s) but is not in the panel list; ignored", gene, n)
    sample = args.sample or sample_name(args.input)
    report = render_report(sample, Path(args.input).name, args.threshold, len(panel),
                           summary, loaded.skipped)
    if args.output:
        try:
            Path(args.output).write_text(report, encoding="utf-8")
        except OSError as err:
            log.error("cannot write the report: %s", err)
            return 2
        print("\n".join(summary_lines(sample, args.threshold, len(panel), summary.results)))
        print(f"Report written to {args.output}")
    else:
        sys.stdout.write(report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
