import numpy as np

from seqdot.kmer import build_array_index, find_array_matches
from seqdot.plot import create_dotplot_arrays
from seqdot.utils import reverse_complement


def add_strand(matches, strand):
    """
    Add strand information to matching coordinates.

    Converts:
        [(x, y), (x, y)]

    into:
        [(x, y, strand), (x, y, strand)]
    """

    return [
        (x, y, strand)
        for x, y in matches
    ]


def ambiguous_character(sequence):
    """
    Character marking an unknown residue: X for amino acids, otherwise N.
    (N is a normal amino acid, asparagine.)
    """

    return "X" if sequence.get("alphabet", "DNA").upper() == "AA" else "N"


def ensure_index(sequence, kmer):
    """
    Build a k-mer index once and reuse it.
    """

    if (
        sequence.get("kmer_index") is None
        or sequence.get("kmer_index_k") != kmer
    ):

        sequence["kmer_index"] = build_array_index(
            sequence["sequence"],
            kmer,
            ambiguous_character(sequence)
        )

        sequence["kmer_index_k"] = kmer


def compare_sequences(
    seq1,
    seq2,
    kmer,
    strand,
    output_file,
    point_size=1,
):
    """
    Compare two sequences and create a dotplot.

    Parameters
    ----------
    seq1 : dict
        First sequence dictionary.

    seq2 : dict
        Second sequence dictionary.

    kmer : int
        K-mer size.

    strand : str
        "forward", "reverse", or "both".

    output_file : str
        Output filename.

    point_size : float
        Size of dots in plot.

    Returns
    -------
    int
        Number of matching k-mers.
    """

    ensure_index(
        seq1,
        kmer
    )

    ambiguous = ambiguous_character(seq1)

    empty = np.empty(0, dtype=np.int64)
    forward = (empty, empty)
    reverse = (empty, empty)

    # Forward comparison
    if strand in ["forward", "both"]:

        forward = find_array_matches(
            seq1["sequence"],
            seq1["kmer_index"],
            seq2["sequence"],
            kmer,
            ambiguous
        )

    # Reverse-complement comparison
    if strand in ["reverse", "both"]:

        x, y = find_array_matches(
            seq1["sequence"],
            seq1["kmer_index"],
            reverse_complement(
                seq2["sequence"],
                seq2.get("alphabet", "DNA")
            ),
            kmer,
            ambiguous
        )

        # Convert to coordinates on the original second sequence
        reverse = (x, seq2["length"] - y - kmer)

    create_dotplot_arrays(
        forward,
        reverse,
        seq1["length"],
        seq2["length"],
        strand=strand,
        name1=seq1["name"],
        name2=seq2["name"],
        output_file=output_file,
        point_size=point_size
    )

    return len(forward[0]) + len(reverse[0])
