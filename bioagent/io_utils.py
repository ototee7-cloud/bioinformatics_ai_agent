from dataclasses import dataclass
from pathlib import Path
import re
from typing import Iterable, List
from io import BytesIO

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


class SequenceInputError(ValueError):
    """Raised when sequence input is malformed or unsupported."""


@dataclass(frozen=True)
class PastedSequence:
    """A normalized pasted sequence and optional FASTA identifier."""

    sequence: str
    identifier: str | None = None
    description: str | None = None
    is_fasta: bool = False


def remove_whitespace(sequence: str) -> str:
    """Remove line breaks and horizontal whitespace without changing symbols."""
    return re.sub(r"\s+", "", sequence).upper()


def parse_pasted_sequences(text: str, sequence_type: str = "DNA") -> list[PastedSequence]:
    """Parse plain or FASTA-formatted pasted text while preserving FASTA metadata."""
    if text is None or not text.strip():
        raise SequenceInputError("Sequence is empty.")

    lines = text.strip().splitlines()
    if not any(line.lstrip().startswith(">") for line in lines):
        sequence = remove_whitespace(text)
        if sequence_type.upper() == "DNA":
            return [PastedSequence(validate_dna(sequence), is_fasta=False)]
        return [PastedSequence(validate_protein(sequence), is_fasta=False)]

    records: list[PastedSequence] = []
    current_header: str | None = None
    sequence_parts: list[str] = []
    for line in lines:
        if line.lstrip().startswith(">"):
            if current_header is not None:
                sequence = remove_whitespace("".join(sequence_parts))
                if not sequence:
                    raise SequenceInputError(
                        f"FASTA record '{current_header}' has an empty sequence."
                    )
                records.append(_build_pasted_record(current_header, sequence, sequence_type))
            header = line.lstrip()[1:].strip()
            if not header:
                raise SequenceInputError("FASTA header is empty.")
            current_header = header
            sequence_parts = []
        else:
            if current_header is None:
                raise SequenceInputError(
                    "Text before the first FASTA header is not allowed."
                )
            sequence_parts.append(line)

    if current_header is not None:
        sequence = remove_whitespace("".join(sequence_parts))
        if not sequence:
            raise SequenceInputError(
                f"FASTA record '{current_header}' has an empty sequence."
            )
        records.append(_build_pasted_record(current_header, sequence, sequence_type))
    if not records:
        raise SequenceInputError("No FASTA records were found.")
    return records


def _build_pasted_record(
    header: str, sequence: str, sequence_type: str
) -> PastedSequence:
    header_parts = header.split(None, 1)
    identifier = header_parts[0]
    description = header_parts[1] if len(header_parts) > 1 else None
    normalized = (
        validate_dna(sequence)
        if sequence_type.upper() == "DNA"
        else validate_protein(sequence)
    )
    return PastedSequence(
        sequence=normalized,
        identifier=identifier,
        description=description,
        is_fasta=True,
    )


def read_sequence_file(path: str | Path, file_format: str | None = None) -> List[SeqRecord]:
    path = Path(path)
    if not path.exists():
        raise SequenceInputError(f"File does not exist: {path}")
    if path.stat().st_size == 0:
        raise SequenceInputError("Input file is empty.")

    fmt = file_format or infer_format(path)
    try:
        records = list(SeqIO.parse(str(path), fmt))
    except Exception as exc:
        raise SequenceInputError(f"Could not parse {fmt.upper()} file: {exc}") from exc
    if not records:
        raise SequenceInputError("No sequence records were found.")

    for index, record in enumerate(records, start=1):
        if not str(record.seq).strip():
            raise SequenceInputError(f"Record {index} has an empty sequence.")
        record.seq = Seq(remove_whitespace(str(record.seq)))
    return records


def infer_format(path: str | Path) -> str:
    suffix = Path(path).suffix.lower()
    fmt = {".fasta": "fasta", ".fa": "fasta", ".fas": "fasta",
           ".fastq": "fastq", ".fq": "fastq"}.get(suffix)
    if fmt is None:
        raise SequenceInputError(
            "Unsupported file extension. Use .fasta/.fa/.fas or .fastq/.fq."
        )
    return fmt


def read_sequence_bytes(
    content: bytes,
    filename: str,
) -> List[SeqRecord]:
    """Parse in-memory FASTA/FASTQ bytes without writing temporary upload files."""
    if not content:
        raise SequenceInputError("Input file is empty.")
    fmt = infer_format(filename)
    try:
        records = list(SeqIO.parse(BytesIO(content), fmt))
    except Exception as exc:
        raise SequenceInputError(f"Could not parse {fmt.upper()} file: {exc}") from exc
    if not records:
        raise SequenceInputError("No sequence records were found.")
    for index, record in enumerate(records, start=1):
        if not str(record.seq).strip():
            raise SequenceInputError(f"Record {index} has an empty sequence.")
        record.seq = Seq(remove_whitespace(str(record.seq)))
    return records


def validate_dna(sequence: str) -> str:
    sequence = remove_whitespace(sequence)
    if not sequence:
        raise SequenceInputError("Sequence is empty.")
    allowed = set("ACGTNRYKMSWBVDH")
    invalid = sorted(set(sequence) - allowed)
    if invalid:
        raise SequenceInputError(
            f"DNA sequence contains invalid symbols: {', '.join(invalid)}"
        )
    return sequence


def validate_protein(sequence: str) -> str:
    sequence = sequence.upper().strip()
    if not sequence:
        raise SequenceInputError("Protein sequence is empty.")
    allowed = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
    invalid = sorted(set(sequence) - allowed)
    if invalid:
        raise SequenceInputError(
            f"Protein sequence contains invalid symbols: {', '.join(invalid)}"
        )
    return sequence
