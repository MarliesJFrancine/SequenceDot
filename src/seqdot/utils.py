from seqdot.alphabet import DNA, RNA, AA

import re
import os


def sanitize_filename(name):
    """
    Convert sequence names into safe filenames.
    """

    name = re.sub(r"[^\w\-\.]", "_", name)

    return name


def make_output_filename(name1, name2, extension="png"):
    """
    Create default output filename from two sequence names.
    """

    name1 = sanitize_filename(name1)
    name2 = sanitize_filename(name2)

    return f"{name1}_vs_{name2}.{extension}"


ALPHABETS = {
    "DNA": DNA,
    "RNA": RNA,
    "AA": AA
}


def clean_sequence(sequence, alphabet="DNA", record_name=None):
    """
    Clean and validate sequence characters.
    """

    alphabet = alphabet.upper()

    if alphabet not in ALPHABETS:
        raise ValueError(
            f"Unknown alphabet '{alphabet}'. "
            f"Choose DNA, RNA, or AA."
        )

    sequence = (
        sequence
        .replace(" ", "")
        .replace("\n", "")
        .upper()
    )

    allowed = ALPHABETS[alphabet]

    invalid = sorted(set(sequence) - allowed)

    if invalid:
        
        invalid_characters = ", ".join(invalid)
        
        if record_name is None:
            raise ValueError(
                f"Invalid characters for {alphabet}: "
                f"{invalid_characters}"
            )
        
        else:
            raise ValueError(
                f"Sequence '{record_name}' contains invalid "
                f"{alphabet} character(s): {invalid_characters}"
            )

    return sequence


def reverse_complement(sequence, alphabet="DNA"):
    """
    Return the reverse complement of a DNA or RNA sequence.
    """

    alphabet = alphabet.upper()

    if alphabet == "RNA":
        bases, complements = "ACGUN", "UGCAN"

    else:
        bases, complements = "ACGTN", "TGCAN"

    if set(sequence) - set(bases):

        invalid = next(
            base
            for base in reversed(sequence)
            if base not in bases
        )

        name = "RNA" if alphabet == "RNA" else "DNA"

        raise ValueError(
            f"Invalid {name} character: {invalid}"
        )

    return sequence.translate(
        str.maketrans(bases, complements)
    )[::-1]


def check_for_gaps(sequence, name="sequence"):
    """
    Check whether a sequence contains alignment gap characters.
    """

    if "-" in sequence:
        return True

    return False


def resolve_threads(threads, total_jobs):
    """
    Resolve the number of worker processes to use.

    Returns
    -------
    tuple
        (workers, mode, cpu_count)
    """

    cpu_count = os.cpu_count() or 1

    if threads == "auto":
        workers = cpu_count
        mode = "auto"

    else:
        try:
            workers = int(threads)
        except ValueError:
            raise ValueError(
                "threads must be an integer or 'auto'"
            )

        if workers < 1:
            raise ValueError(
                "threads must be at least 1"
            )

        mode = "user"

    workers = min(workers, total_jobs)

    return workers, mode