from io import BytesIO, StringIO

import pandas as pd
from Bio.Blast import NCBIXML


def parse_blast_xml(text: str) -> pd.DataFrame:
    records = []
    for result in NCBIXML.parse(StringIO(text)):
        for hit in result.alignments:
            for hsp in hit.hsps:
                records.append({
                    "query": result.query,
                    "subject": hit.title,
                    "accession": hit.accession,
                    "identity": hsp.identities,
                    "alignment_length": hsp.align_length,
                    "identity_percent": round(100 * hsp.identities / hsp.align_length, 2)
                    if hsp.align_length else 0.0,
                    "e_value": hsp.expect,
                    "bit_score": hsp.bits,
                })
    if not records:
        return pd.DataFrame(columns=["query", "subject", "accession", "identity",
                                     "alignment_length", "identity_percent", "e_value", "bit_score"])
    return pd.DataFrame(records).sort_values(["e_value", "bit_score"], ascending=[True, False])


def parse_blast_tabular(text: str) -> pd.DataFrame:
    columns = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
               "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    text = text.strip()
    if not text:
        return pd.DataFrame(columns=columns)
    rows = [line.split("\t") for line in text.splitlines() if line.strip() and not line.startswith("#")]
    records = []
    for row in rows:
        if len(row) < 12:
            continue
        records.append(dict(zip(columns, row)))
    if not records:
        raise ValueError("No valid BLAST tabular rows found. Expected 12-tabular columns.")
    frame = pd.DataFrame(records)
    frame["pident"] = pd.to_numeric(frame["pident"])
    frame["length"] = pd.to_numeric(frame["length"])
    frame["evalue"] = pd.to_numeric(frame["evalue"])
    frame["bitscore"] = pd.to_numeric(frame["bitscore"])
    return frame.sort_values(["evalue", "bitscore"], ascending=[True, False])
