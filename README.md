# NGS coverage report

Per-gene coverage report from sambamba output for the 84-gene congenital myopathy and
congenital muscular dystrophy panel. A gene fails if any of its exons has less than
100% of bases covered at the chosen depth (30x by default).

## Requirements

Python 3.9 or newer, pandas 2.1 or newer, and numpy. Tested on Python 3.9, 3.10 and 3.12
with pandas 2.1 to 3.0.

    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt

## Usage

    python coverage_report.py \
        --input  SAMPLE.sambamba_output.txt \
        --genelist panel_genes.txt \
        --threshold 30 \
        --output report.txt

`--threshold` selects the `percentage<T>` column of the sambamba file (for example
`percentage30`). If the file has no such column the script stops with an error that lists
the columns it does have. Without `--output` the report is printed to the terminal. Warnings
go to stderr. The exit code is 0 on success and 2 if the run could not be completed.
`--sample` overrides the sample name, which is otherwise taken from the file name.

## Output

1. A summary line, for example `Sample NGS148_34: N/84 genes below 30x threshold`, with a
   breakdown into genes with failing exons, MISSING genes and INCOMPLETE genes.
2. A table of every gene that does not pass: `GeneSymbol TotalExons FailingExons
   MinCoverage% WorstExon(chr:start-end) Status`.
3. The failing exons of those genes with coordinates, mean coverage and transcript accession.
4. Exons that could not be assessed, and notes on any rows that were skipped.

Status is `FAIL` (at least one exon below 100%), `MISSING` (panel gene with no rows in the
sambamba file) or `INCOMPLETE` (every exon that could be read is at 100%, but at least one
exon had an unusable coverage value).

## Method and decisions

- The gene symbol is split from `GeneSymbol;Accession`. Several transcripts of one gene are
  one gene, and exons are de-duplicated on chromosome, start and end, so an exon shared by two
  transcripts is counted once.
- A gene's coverage is the minimum over its exons, so a single short exon below threshold
  fails the whole gene. The reasoning, and why a weighted mean is not used, is in the module
  docstring and in a comment at the aggregation step.
- `MISSING` genes count as below threshold in the summary line, because no coverage was shown.
- Malformed rows (missing gene symbol, non-numeric or out-of-range percentage, invalid
  interval, wrong number of columns) are logged and skipped. If a skipped row has a readable
  gene symbol, that gene is reported as `INCOMPLETE` and never as passing, because one of its
  exons was not assessed.
- The `Size` column is not used. It is constant per transcript and is not an exon length.
- The input is a BED-derived table. Columns 1 to 3 are read by position (chrom, start, end).
  The header is split on any whitespace because some names in the example are joined by
  spaces. Coordinates are reported as in the file: BED-style, 0-based start, end exclusive.
- Rows separated by spaces instead of tabs are accepted, with a note in the report. A file
  containing more than one `sampleName` is refused because it would merge samples.

## Tests

    python -m unittest -v

One test runs the example sample and is skipped unless the example input files are placed next
to the tests. They are not included in this repository.
