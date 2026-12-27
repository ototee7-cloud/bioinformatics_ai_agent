from typing import Literal

from Bio import Align

from .io_utils import SequenceInputError


def align_pairwise(
    seq1: str,
    seq2: str,
    mode: Literal["global", "local"] = "global",
    match: int = 2,
    mismatch: int = -1,
    open_gap: int = -2,
    extend_gap: float = -0.5,
) -> list[str]:
    if not seq1 or not seq2:
        raise SequenceInputError("Both sequences are required for alignment.")
    aligner = Align.PairwiseAligner()
    aligner.mode = mode
    aligner.match_score = match
    aligner.mismatch_score = mismatch
    aligner.open_gap_score = open_gap
    aligner.extend_gap_score = extend_gap
    alignments = aligner.align(seq1.upper(), seq2.upper())
    return [str(alignment) for alignment in alignments[:5]]
