from collections import defaultdict

import numpy as np


def build_kmer_index(sequence, k):
    """
    Build an index of k-mers and their positions.

    Returns:
        dictionary:
        k-mer -> list of positions
    """

    index = defaultdict(list)

    for i in range(len(sequence) - k + 1):
        kmer = sequence[i:i+k]
        index[kmer].append(i)

    return index


def find_kmer_matches(sequence, index, k):
    """
    Find matching k-mers between a sequence and an index.

    Returns:
        list of (position_in_indexed_sequence,
                 position_in_sequence)
    """

    matches = []

    for j in range(len(sequence) - k + 1):

        kmer = sequence[j:j+k]

        if kmer in index:

            for i in index[kmer]:
                matches.append((i, j))

    return matches


# ---------------------------------------------------------------------------
# NumPy implementation used by the command-line tool.
#
# It works on whole arrays instead of looping over positions in Python, and
# it skips k-mers containing the ambiguous character (N or X). Otherwise it
# reports the same matches as build_kmer_index + find_kmer_matches.
# ---------------------------------------------------------------------------

# Any large odd number works as the base of the rolling hash (mod 2**64).
_BASE = 0x9E3779B97F4A7C15


def _encode(sequence):
    return np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)


def hash_kmers(sequence, k):
    """
    Return one 64-bit hash for every k-mer in the sequence.

    Hashes of length 1, 2, 4, ... are combined, so only about log2(k)
    passes over the sequence are needed.
    """

    n = len(sequence) - k + 1

    if n <= 0:
        return np.empty(0, dtype=np.uint64)

    block = _encode(sequence).astype(np.uint64)
    block_length = 1
    result = None
    result_length = 0
    remaining = k

    while True:

        if remaining & 1:

            if result is None:
                result = block
            else:
                size = len(sequence) - (result_length + block_length) + 1
                factor = np.uint64(pow(_BASE, block_length, 2**64))
                result = (
                    result[:size] * factor
                    + block[result_length:result_length + size]
                )

            result_length += block_length

        remaining >>= 1

        if not remaining:
            return result[:n]

        factor = np.uint64(pow(_BASE, block_length, 2**64))
        block = block[:-block_length] * factor + block[block_length:]
        block_length *= 2


def _sorted_kmers(sequence, k, ambiguous):
    """
    Return (sorted k-mer hashes, their positions), leaving out every
    k-mer that contains the ambiguous character.
    """

    hashes = hash_kmers(sequence, k)
    positions = np.arange(len(hashes))

    if ambiguous and ambiguous in sequence:

        # Number of ambiguous characters before each position
        seen = np.concatenate(
            ([0], np.cumsum(_encode(sequence) == ord(ambiguous)))
        )
        positions = np.flatnonzero(seen[k:] == seen[:len(hashes)])
        hashes = hashes[positions]

    order = np.argsort(hashes)

    return hashes[order], positions[order]


def build_array_index(sequence, k, ambiguous="N"):
    """
    Index a sequence as (sorted k-mer hashes, their positions).

    ambiguous is "N" for DNA and RNA, and "X" for amino acids.
    """

    return _sorted_kmers(sequence, k, ambiguous)


def find_array_matches(indexed_sequence, index, sequence, k, ambiguous="N"):
    """
    Find matching k-mers between a sequence and an array index.

    Returns:
        two arrays: positions in the indexed sequence and
        positions in the query sequence
    """

    sorted_hashes, positions = index

    # Looking up the queries in sorted order is much kinder to the CPU cache.
    query, query_positions = _sorted_kmers(sequence, k, ambiguous)

    left = np.searchsorted(sorted_hashes, query, side="left")
    counts = np.searchsorted(sorted_hashes, query, side="right") - left

    hit = counts > 0
    left, counts, query_positions = left[hit], counts[hit], query_positions[hit]

    total = int(counts.sum())

    starts = np.repeat(left - (np.cumsum(counts) - counts), counts)
    x = positions[starts + np.arange(total)]
    y = np.repeat(query_positions, counts)

    # Check the actual letters, so that a hash collision can never
    # show up as a false match.
    a = _encode(indexed_sequence)
    b = _encode(sequence)
    keep = np.ones(total, dtype=bool)
    chunk = 1_000_000

    for start in range(0, total, chunk):
        part = slice(start, start + chunk)
        for offset in range(k):
            keep[part] &= a[x[part] + offset] == b[y[part] + offset]

    if not keep.all():
        x, y = x[keep], y[keep]

    return x, y
