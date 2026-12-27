from dataclasses import asdict, dataclass
from typing import Iterable

from Bio.Seq import Seq

from .io_utils import SequenceInputError, validate_dna


@dataclass(frozen=True)
class ORF:
    frame: int
    start: int
    end: int
    length_nt: int
    protein: str


def gc_content(sequence: str) -> float:
    dna = validate_dna(sequence)
    usable = len(dna.replace("N", ""))
    if usable == 0:
        return 0.0
    return 100.0 * sum(dna.count(base) for base in ("G", "C")) / usable


def basic_statistics(sequence: str, sequence_type: str = "DNA") -> dict:
    sequence = sequence.strip().upper()
    if not sequence:
        raise SequenceInputError("Sequence is empty.")
    result = {
        "length": len(sequence),
        "sequence_type": sequence_type,
        "counts": {base: sequence.count(base) for base in sorted(set(sequence))},
    }
    if sequence_type.upper() == "DNA":
        result["gc_percent"] = round(gc_content(sequence), 2)
    return result


def find_orfs(sequence: str, min_length_nt: int = 30) -> list[dict]:
    dna = validate_dna(sequence)
    if min_length_nt < 3:
        raise SequenceInputError("Minimum ORF length must be at least 3 nt.")

    seq = Seq(dna)
    matches: list[ORF] = []
    for strand, strand_seq in ((1, seq), (-1, seq.reverse_complement())):
        for frame in range(3):
            start = frame
            while start < len(strand_seq) - 2:
                if strand_seq[start:start + 3] == Seq("ATG"):
                    end = start + 3
                    stop_found = False
                    while end + 3 <= len(strand_seq):
                        codon = strand_seq[end:end + 3]
                        if str(codon) in {"TAA", "TAG", "TGA"}:
                            stop_found = True
                            break
                        end += 3
                    coding_end = end + 3 if stop_found else (
                        len(strand_seq) - ((len(strand_seq) - start) % 3)
                    )
                    length_nt = coding_end - start
                    if length_nt >= min_length_nt:
                        protein = str(strand_seq[start:coding_end].translate(to_stop=True))
                        if strand == 1:
                            actual_start = start + 1
                            actual_end = coding_end
                        else:
                            actual_start = len(seq) - (coding_end - 1)
                            actual_end = len(seq) - start
                        matches.append(ORF(strand * (frame + 1), actual_start + 1,
                                           actual_end, length_nt, protein))
                    start = end + 3
                else:
                    start += 3
    matches.sort(key=lambda item: (item.start, item.frame))
    return [asdict(item) for item in matches]
