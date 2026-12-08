"""Core utilities for analyzing DNA sequences.

The module keeps the science simple and explicit: it reads a DNA sequence,
counts the four canonical bases, computes GC content, and returns the reverse
complement. A small matplotlib helper renders the base composition as a bar
chart, and a CLI makes the same analysis usable outside a notebook.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping

DNA_BASES: tuple[str, ...] = ("A", "T", "C", "G")
_COMPLEMENT = str.maketrans("ATCGatcg", "TAGCtagc")


@dataclass(frozen=True)
class AnalysisResult:
    """Summary statistics for a single DNA sequence."""

    sequence: str
    length: int
    counts: Mapping[str, int]
    gc_content: float
    reverse_complement: str

    def as_dict(self) -> dict[str, object]:
        return {
            "length": self.length,
            "counts": dict(self.counts),
            "gc_content": round(self.gc_content, 2),
            "reverse_complement": self.reverse_complement,
        }


def clean_sequence(text: str) -> str:
    """Normalize a raw sequence: drop FASTA headers and whitespace, uppercase.

    Lines beginning with ``>`` are treated as FASTA headers. Digits and
    punctuation are ignored so that pasted sequences with line numbers or
    spaces still parse cleanly.
    """
    lines = [line for line in text.splitlines() if not line.startswith(">")]
    joined = "".join(lines).upper()
    return "".join(ch for ch in joined if ch.isalpha())


def read_sequence(path: str | Path) -> str:
    """Read and clean a DNA sequence from a plain-text or FASTA file."""
    return clean_sequence(Path(path).read_text(encoding="utf-8"))


def validate_sequence(sequence: str) -> str:
    """Return the cleaned sequence or raise ``ValueError`` on invalid symbols.

    ``N`` (unknown base) is tolerated; every other non-ACGT symbol is rejected.
    """
    cleaned = clean_sequence(sequence)
    if not cleaned:
        raise ValueError("DNA sequence is empty.")
    invalid = sorted(set(cleaned) - set(DNA_BASES) - {"N"})
    if invalid:
        raise ValueError(f"Invalid DNA symbols: {', '.join(invalid)}")
    return cleaned


def count_bases(sequence: str) -> dict[str, int]:
    """Count occurrences of A, T, C and G in ``sequence``."""
    seq = validate_sequence(sequence)
    return {base: seq.count(base) for base in DNA_BASES}


def gc_content(sequence: str) -> float:
    """Return GC content as a percentage of all bases (0.0 - 100.0)."""
    seq = validate_sequence(sequence)
    gc = seq.count("G") + seq.count("C")
    return 100.0 * gc / len(seq)


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of ``sequence`` (5' -> 3')."""
    return validate_sequence(sequence).translate(_COMPLEMENT)[::-1]


def analyze(sequence: str) -> AnalysisResult:
    """Compute all summary statistics for a DNA sequence in one pass."""
    seq = validate_sequence(sequence)
    counts = {base: seq.count(base) for base in DNA_BASES}
    gc = 100.0 * (counts["G"] + counts["C"]) / len(seq)
    return AnalysisResult(
        sequence=seq,
        length=len(seq),
        counts=counts,
        gc_content=gc,
        reverse_complement=seq.translate(_COMPLEMENT)[::-1],
    )


def gc_by_window(sequence: str, window: int = 50, step: int | None = None) -> tuple[list[int], list[float]]:
    """Compute GC content over sliding windows.

    Returns the window start positions and the matching GC percentages.
    """
    if window <= 0:
        raise ValueError("window must be positive.")
    seq = validate_sequence(sequence)
    step = step or window
    starts: list[int] = []
    values: list[float] = []
    for start in range(0, max(len(seq) - window + 1, 1), step):
        chunk = seq[start : start + window]
        if not chunk:
            break
        starts.append(start)
        values.append(100.0 * (chunk.count("G") + chunk.count("C")) / len(chunk))
    return starts, values


def plot_base_counts(result: AnalysisResult, ax=None):
    """Draw a bar chart of base counts; return the matplotlib Figure."""
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(6, 4))
    bases = list(DNA_BASES)
    counts = [result.counts[base] for base in bases]
    colors = {"A": "#4C72B0", "T": "#DD8452", "C": "#55A868", "G": "#C44E52"}
    bars = ax.bar(bases, counts, color=[colors[b] for b in bases])
    ax.bar_label(bars, padding=2)
    ax.set_title(f"Base composition (GC = {result.gc_content:.1f}%)")
    ax.set_xlabel("Base")
    ax.set_ylabel("Count")
    ax.set_ylim(0, max(counts, default=0) * 1.15 + 1)
    return ax.figure


def plot_gc_profile(sequence: str, window: int = 50, ax=None):
    """Draw GC content across sliding windows; return the matplotlib Figure."""
    import matplotlib.pyplot as plt

    starts, values = gc_by_window(sequence, window=window)
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 3.5))
    ax.plot(starts, values, color="#4C72B0", linewidth=1.5)
    ax.axhline(gc_content(sequence), color="#C44E52", linestyle="--", label="overall GC")
    ax.set_title(f"GC content across sequence (window = {window} bp)")
    ax.set_xlabel("Position (bp)")
    ax.set_ylabel("GC content (%)")
    ax.set_ylim(0, 100)
    ax.legend(loc="lower right")
    return ax.figure


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Analyze a DNA sequence.")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("-f", "--file", help="Path to a plain-text or FASTA file.")
    source.add_argument("-s", "--sequence", help="DNA sequence as a literal string.")
    parser.add_argument("-o", "--output", help="Save the base-count chart to this image path.")
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    sequence = read_sequence(args.file) if args.file else args.sequence
    result = analyze(sequence)

    print(f"Length:            {result.length} bp")
    print("Base counts:       " + ", ".join(f"{b}={n}" for b, n in result.counts.items()))
    print(f"GC content:        {result.gc_content:.2f}%")
    print(f"Reverse complement:{result.reverse_complement}")

    if args.output:
        import matplotlib

        matplotlib.use("Agg")
        figure = plot_base_counts(result)
        figure.tight_layout()
        figure.savefig(args.output, dpi=150)
        print(f"Chart saved to:    {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
