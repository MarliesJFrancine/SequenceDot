import random

import pytest

from seqdot.compare import compare_sequences
from seqdot.fasta import read_fasta
from seqdot.kmer import (
    build_array_index,
    build_kmer_index,
    find_array_matches,
    find_kmer_matches,
)


@pytest.mark.parametrize("k", [1, 3, 11, 32, 33, 100])
def test_array_matches_equal_reference(k):

    rng = random.Random(k)
    first = "".join(rng.choices("ACGTN", k=400))
    second = first[50:300] + "".join(rng.choices("ACGTN", k=150))

    # k-mers containing N are expected to be left out
    expected = sorted(
        (i, j)
        for i, j in find_kmer_matches(second, build_kmer_index(first, k), k)
        if "N" not in first[i:i + k]
    )

    x, y = find_array_matches(
        first, build_array_index(first, k), second, k
    )

    assert sorted(zip(x.tolist(), y.tolist())) == expected


@pytest.mark.parametrize(
    "alphabet, sequence, expected",
    [
        ("DNA", "ACGTNNNNACGT", 4),
        ("RNA", "ACGUNNNNACGU", 4),
        # X is skipped in proteins, but N (asparagine) is not
        ("AA", "MKVLXXXXMKVL", 4),
        ("AA", "MKVLNNNNMKVL", 11),
    ],
)
def test_ambiguous_kmers_are_skipped(tmp_path, alphabet, sequence, expected):

    fasta = tmp_path / "s.fasta"
    fasta.write_text(f">s\n{sequence}\n")
    record = read_fasta(fasta, alphabet)

    matches = compare_sequences(
        record,
        record,
        kmer=4,
        strand="forward",
        output_file=str(tmp_path / "plot.png")
    )

    assert matches == expected
