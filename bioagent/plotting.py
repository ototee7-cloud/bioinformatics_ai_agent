from pathlib import Path

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import matplotlib.pyplot as plt
    import pandas as pd


def plot_sequence_composition(sequence: str, title: str = "Base Composition"):
    import matplotlib.pyplot as plt

    sequence = sequence.upper()
    counts = {base: sequence.count(base) for base in sorted(set(sequence))}
    fig, ax = plt.subplots()
    ax.bar(counts.keys(), counts.values(), color="#4C78A8")
    ax.set_xlabel("Symbol")
    ax.set_ylabel("Count")
    ax.set_title(title)
    fig.tight_layout()
    return fig


def plot_blast_hits(frame):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    if "identity_percent" in frame:
        values = frame.head(20)["identity_percent"]
        labels = frame.head(20)["subject"].astype(str)
        ax.barh(list(reversed(labels)), list(reversed(values)), color="#59A14F")
        ax.set_xlabel("Identity (%)")
    elif "pident" in frame:
        values = frame.head(20)["pident"]
        labels = frame.head(20)["sseqid"].astype(str)
        ax.barh(list(reversed(labels)), list(reversed(values)), color="#59A14F")
        ax.set_xlabel("Identity (%)")
    ax.set_title("Top BLAST Hits")
    fig.tight_layout()
    return fig
