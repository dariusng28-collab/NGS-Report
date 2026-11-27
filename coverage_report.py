#!/usr/bin/env python3
r"""Per-gene coverage report from sambamba output (congenital myopathy / CMD panel).

Usage:
    python coverage_report.py \
        --input SAMPLE.sambamba_output.txt \
        --genelist panel_genes.txt \
        --threshold 30 \
        --output report.txt

Needs Python 3.9+, pandas and numpy (see requirements.txt).

About the input
    The sambamba file is a BED-style table: columns 1-3 are chrom, start and end, and in
    the example the first six are BED6 followed by the coverage columns. I read those three
    by position and ignore what the header calls them (the example says
    chromosome/StartPosition/EndPosition, native sambamba says chrom/chromStart/chromEnd).
    The gene column is found by the name 'GeneSymbol;Accession' (column 7 if there is no
    such name) and the coverage column by the name percentage<T>, which is what --threshold
    picks.
    Coordinates are printed as they are in the file, BED style: 0-based start, end exclusive,
    so add 1 to the start for IGV or UCSC. Rows split by spaces instead of tabs are still
    read, with a note in the report. A byte-order mark and 'track', 'browser' and '#' lines
    are ignored, and a file with more than one sampleName is refused because it would merge
    two samples.

How genes are scored
    A gene passes only if every exon is at 100% for the chosen depth, so its score is the
    minimum percentage<T> over its exons. The panel has to cover every coding base at >= T
    reads, so one exon below 100% is a fail however good the others look. Exons are
    de-duplicated on chrom/start/end first, which is how a gene with several transcript
    accessions (TTN) ends up as one gene with its shared exons counted once.

Why the minimum and not a weighted mean (the Part B discussion)
    A length-weighted mean is the fraction of the gene's bases that reach T. That is a fair
    overall summary but it hides local failures. In the example sample SELENON has one exon
    at 49.3% and still a weighted mean of 94.9%, and BIN1 has one exon at 99.9% with a
    weighted mean of 99.995%. Any "mean >= X%" rule lets both through, and a single missed
    coding exon can be enough to miss a pathogenic variant. The minimum can't hide anything
    and it points straight at the exon that needs follow-up (manual review, another assay or
    Sanger). The cost is that it is strict and flags genes with one marginal exon, which I
    think is the right way to be wrong for a diagnostic test. A weighted mean would also need
    exon lengths (end - start), and the Size column is not an exon length, see read_rows.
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
    # BED columns 1-3 are chrom, start, end by definition, so I use them by position.
    # Just warn if the header names for them look odd.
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
    # Size is never read. It is the same on every row of a transcript, it equals
    # end - start in only 1 of 2132 rows, and it isn't the summed exon length either,
    # so it can't be an exon length.
    # I split the lines myself because pd.read_csv quietly pads short rows and skips
    # long ones, so I would lose the bad rows and their line numbers.
    records, skipped = [], []
    wrong_shape = respaced = 0
    with open(path, encoding="utf-8-sig") as fh:
        n_fields, cols = parse_header(fh.readline(), threshold)
        pick = [cols[k] for k in ("chrom", "start", "end", "gene_field", "pct", "mean", "sample")]
        for lineno, line in enumerate(fh, start=2):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue    # skip blank lines and BED metadata (comments, repeated headers)
            fields = line.split("\t")
            if len(fields) != n_fields:
                # Not tab separated (spaces, padding, doubled or trailing tabs). Nothing
                # in a sambamba row contains whitespace, so splitting on whitespace is
                # fine if it gives exactly the right number of fields. A row with an
                # empty field gives fewer and is still rejected, so columns never shift.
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
    # to_numeric turns 'NA' and 'nan' into NaN but leaves 'inf', and nan < 100 is
    # False, so a nan exon would look like a pass. Catch all of these here.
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
    # A bad row with a readable gene still matters: that exon's coverage is unknown.
    # Keep it so the gene is marked INCOMPLETE and not PASS.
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
    # An exon that failed to parse under one accession but parsed fine under another
    # (could happen for TTN) was assessed after all.
    have = set(zip(exons["gene"], exons["locus"]))
    unas = loaded.unassessable
    keep = np.fromiter(((g, l) not in have and g in panel
                        for g, l in zip(unas["gene"], unas["locus"])), dtype=bool, count=len(unas))
    unas = unas.loc[keep]

    # Aggregation: a gene's value is the minimum percentage<T> over its unique exons,
    # so it only passes if every exon is at 100%. One short exon below threshold fails
    # the whole gene. A mean, even one weighted by length, would hide that (BIN1 has
    # an exon at 99.9% but a weighted mean of 99.995%). Exons are unique per
    # chrom/start/end, so extra transcript accessions (TTN) don't double count.
    failing = exons[exons["pct"] < PASS_PERCENT]
    # worst exon = lowest percentage. Ties (NEB has lots of 0% exons) go to the lowest
    # mean coverage, then the earliest position, so the pick is always the same.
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
    # INCOMPLETE = every exon we could measure is fine but at least one couldn't be
    # assessed. MinCoverage% and WorstExon always describe the same measured exon
    # ('-' if none could be measured). Unassessable exons get their own section and
    # are never shown as the worst exon.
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
        text = f"{value:.10g}"      # don't print a failing value as 100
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
    # if the terminal can't show a character from a bad input row, print an escape
    # for it instead of crashing
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="backslashreplace")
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
