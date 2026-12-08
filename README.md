# DNA Sequence Analyzer

A small, dependency-light Python toolkit for basic DNA analysis. It reads a
sequence, counts the four canonical bases, computes GC content, returns the
reverse complement, and renders the results as charts.

## Features

- Read plain-text or FASTA sequences (headers, whitespace and line breaks handled).
- Count A, T, C and G; `N` (unknown base) is tolerated.
- Calculate GC content as a percentage.
- Compute the reverse complement (5' -> 3').
- Plot base composition and a sliding-window GC profile.
- Use the same functions from a script, the command line, or a Jupyter notebook.

## Project layout

```
dna_analyzer.py          # core functions, plotting helpers and CLI
dna_analysis.ipynb       # guided Jupyter notebook (executed, charts included)
data/hbb_fragment.fasta  # 480 bp human HBB sample sequence
test_dna_analyzer.py     # pytest suite
requirements.txt
```

## Setup

```bash
python -m pip install -r requirements.txt
```

## Command line

```bash
python dna_analyzer.py -f data/hbb_fragment.fasta
python dna_analyzer.py -s "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG" -o chart.png
```

Example output:

```
Length:            480 bp
Base counts:       A=94, T=123, C=121, G=142
GC content:        54.79%
Reverse complement:AACCTTTAATAGAAATTGGACAGCAAGAAAGCGAGCTT...
Chart saved to:    chart.png
```

## Notebook

```bash
jupyter nbconvert --to notebook --execute --inplace dna_analysis.ipynb
jupyter notebook dna_analysis.ipynb
```

The notebook is already executed, so the charts are visible when opened.

## Python API

```python
from dna_analyzer import analyze, read_sequence, plot_base_counts

sequence = read_sequence("data/hbb_fragment.fasta")
result = analyze(sequence)

print(result.length)             # 480
print(result.counts)             # {'A': 94, 'T': 123, 'C': 121, 'G': 142}
print(f"{result.gc_content:.2f}%")  # 54.79%
print(result.reverse_complement)
plot_base_counts(result)
```

## Tests

```bash
python -m pytest -q
```

## Notes on the sample data

`data/hbb_fragment.fasta` is a 480 bp fragment of the human hemoglobin subunit
beta (`HBB`) coding sequence. It is included as a realistic demo input; the
tools work with any valid DNA sequence.
