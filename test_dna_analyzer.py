import pytest

from dna_analyzer import (
    analyze,
    clean_sequence,
    count_bases,
    gc_by_window,
    gc_content,
    read_sequence,
    reverse_complement,
    validate_sequence,
)


def test_clean_sequence_strips_fasta_and_whitespace():
    raw = ">header\nacg t\nTT\n"
    assert clean_sequence(raw) == "ACGTTT"


def test_count_bases_is_case_insensitive():
    assert count_bases("AACCGGTT") == {"A": 2, "T": 2, "C": 2, "G": 2}


def test_gc_content_known_value():
    assert gc_content("GGCCATAT") == pytest.approx(50.0)


def test_gc_content_all_gc():
    assert gc_content("GCGC") == pytest.approx(100.0)


def test_reverse_complement():
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("AAAA") == "TTTT"


def test_analyze_combines_statistics():
    result = analyze("ATGC")
    assert result.length == 4
    assert dict(result.counts) == {"A": 1, "T": 1, "C": 1, "G": 1}
    assert result.gc_content == pytest.approx(50.0)
    assert result.reverse_complement == "GCAT"


def test_n_bases_are_tolerated():
    assert count_bases("ACGTN") == {"A": 1, "T": 1, "C": 1, "G": 1}


def test_invalid_symbols_rejected():
    with pytest.raises(ValueError, match="Invalid DNA symbols"):
        validate_sequence("ACGTX")


def test_empty_sequence_rejected():
    with pytest.raises(ValueError, match="empty"):
        validate_sequence("   ")


def test_gc_by_window_lengths_match():
    starts, values = gc_by_window("GCGCATAT", window=4, step=2)
    assert len(starts) == len(values)
    assert values[0] == pytest.approx(100.0)
    assert values[1] == pytest.approx(50.0)


def test_read_sequence_from_sample_file():
    seq = read_sequence("data/hbb_fragment.fasta")
    assert len(seq) == 480
    assert set(seq) <= {"A", "T", "C", "G"}
