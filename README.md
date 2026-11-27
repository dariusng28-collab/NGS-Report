# NGS coverage report

A small Python script I wrote for the CUH coding exercise. It reads the sambamba coverage
output for one sample and reports which genes of the 84-gene congenital myopathy and
muscular dystrophy panel are not fully covered at 30x. A gene fails if any of its exons has
less than 100% of its bases covered at the chosen depth.

## Setup

You need Python 3.9 or newer, pandas and numpy:

    pip install -r requirements.txt

I tried it on Python 3.9 to 3.13 with pandas 2.1 to 3.1.

## Running it

    python coverage_report.py \
        --input SAMPLE.sambamba_output.txt \
        --genelist panel_genes.txt \
        --threshold 30 \
        --output report.txt

`--threshold` picks the `percentage<T>` column in the sambamba file (`percentage30` for 30).
If that column isn't in the file the script stops and lists the ones it did find. Leave out
`--output` to print the report in the terminal. Warnings go to stderr, and the exit code is 0
normally and 2 if the run couldn't finish. `--sample` sets the sample name used in the
summary line, otherwise it is taken from the file name.

## What you get

First a summary line, for example `Sample NGS001_01: 8/84 genes below 30x threshold`. Then a
table of the genes that don't pass, with the columns GeneSymbol, TotalExons, FailingExons,
MinCoverage%, WorstExon(chr:start-end) and Status. After that come the failing exons with
their coordinates, mean coverage and transcript, so they can be followed up. Skipped rows
and exons that couldn't be assessed are listed at the end.

Status is `FAIL` (at least one exon below 100%), `MISSING` (the panel gene isn't in the
sambamba file at all) or `INCOMPLETE` (every exon that could be read is fine, but at least
one had an unusable value).

## Decisions

- The gene symbol comes from the `GeneSymbol;Accession` column. A gene with several
  transcripts (TTN has two) is one gene, and an exon shared by two transcripts is counted once.
- A gene is scored by its worst exon, so one short exon below threshold fails it. The
  docstring at the top of `coverage_report.py` explains why I didn't use a weighted mean.
- A `MISSING` gene counts towards the "below threshold" number in the summary, because no
  coverage was shown for it.
- Rows with a missing gene symbol, a non-numeric or out-of-range percentage, a bad interval or
  the wrong number of columns are skipped with a warning. If the row still has a readable gene
  symbol, that gene is marked `INCOMPLETE` and not passing, since one of its exons wasn't assessed.
- I don't use the `Size` column. It is the same on every row of a transcript, so it can't be an
  exon length.
- The file is BED-style, so chrom, start and end are read by position. The header is split on
  any whitespace because some names in the example are joined by spaces. Coordinates are
  printed as in the file (0-based start), so add 1 to the start for IGV.
- Rows split by spaces instead of tabs are still read, with a note in the report. A file with
  more than one `sampleName` is refused so two samples can't get merged.

## Tests

    python -m unittest -v

One test runs the real example sample and is skipped unless the example files are next to the
tests. They aren't in this repo.
