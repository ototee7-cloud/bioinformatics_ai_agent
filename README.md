# Bioinformatics AI Agent

A modular, reproducible Streamlit application for sequence-file validation, DNA/protein analysis, pairwise alignment, BLAST interpretation, visualization, and CSV export.

## Architecture

```text
app.py                 Streamlit interface
bioagent/
  io_utils.py          FASTA/FASTQ parsing and validation
  analysis.py          GC content, statistics, ORF detection
  alignment.py         Biopython pairwise alignment
  blast.py             BLAST XML and tabular parsing
  llm.py               Ollama and OpenAI-compatible LLM interface
  plotting.py          Matplotlib figures
  export.py            CSV export
data/                  Example inputs
tests/                 Focused unit tests
```

## Project Documentation

- [Development of a Python-Based Bioinformatics AI Agent](Bioinformatics_AI_Agent_Project_Summary.pdf)

The UI calls small domain functions rather than embedding analysis in Streamlit. This makes the logic testable and easy to reuse in notebooks or APIs.

## Application Screenshots

### Homepage

![Bioinformatics AI Agent homepage](screenshots/homepage.png)

### Sequence Analysis

![DNA sequence statistics and GC content](screenshots/sequence_analysis.png)

### Alignment

![Pairwise alignment interface](screenshots/alignment.png)

### AI Assistant

![AI Assistant Ollama response](screenshots/ai_assistant.png)

## Installation

Python 3.10 or newer is recommended.

```powershell
cd C:\Users\otote\OneDrive\Documents\Biojava\bioinformatics_ai_agent
python -m venv .venv
\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pip install -e .
```

## Ollama setup on Ubuntu or WSL

Ollama is the default AI provider and does not require a paid API key.

```bash
curl -fsSL https://ollama.com/install.sh | sh
ollama serve
```

Keep `ollama serve` running in one terminal. In another Ubuntu/WSL terminal,
download a supported chat model:

```bash
ollama pull llama3.2
ollama list
```

Optional Ollama environment values:

```bash
export LLM_PROVIDER=ollama
export OLLAMA_BASE_URL=http://localhost:11434
export OLLAMA_MODEL=llama3.2
OLLAMA_TIMEOUT_SECONDS=30
```

The provider can also be selected directly in the **AI Assistant** tab. If
Ollama is unavailable, the application reports a clear connection or timeout
error instead of failing silently.

Copy `.env.example` to `.env`. Ollama is the default and needs no API key.
To use an external OpenAI-compatible provider instead, set these variables:

```powershell
$env:LLM_API_KEY="your-key"
$env:LLM_MODEL="gpt-4o-mini"
$env:LLM_BASE_URL="https://api.openai.com/v1"
```

Linux or WSL can use the same `.env` file through `python-dotenv`:

```bash
cp .env.example .env
nano .env
```

Set `LLM_API_KEY` to a valid OpenAI-compatible API key. `LLM_MODEL` and
`LLM_BASE_URL` are optional and default to the values shown in `.env.example`.
The key is loaded only from environment variables or `.env`; it is never written
into source code or the browser session. When no key is configured, analysis
still works and the AI Assistant clearly reports that it is unavailable.

Do not enter patient-identifiable or confidential information into the external
LLM chat. The Assistant sends only the chat text and any analysis context that
you explicitly enable.

## Run

```powershell
streamlit run app.py
```

Open the local URL shown in the terminal.

## Linux/WSL launch commands

```bash
cd /mnt/c/Users/otote/OneDrive/Documents/Biojava/bioinformatics_ai_agent
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pip install -e .
cp -n .env.example .env
python -m streamlit run app.py
```

In Ubuntu/WSL, use a separate terminal for Ollama:

```bash
ollama serve
```

Then open `http://localhost:8501`. Ollama remains the default. Select
**External API** in the AI Assistant tab only when `LLM_API_KEY` is configured.

## Example workflow

1. Open **Sequence Files** and upload `data/example_dna.fasta`, `data/example.fastq`, or `data/example_protein.fasta`.
2. Open **Sequence Analysis** and paste a sequence.
3. Run ORF detection or generate a composition chart.
4. Use **Alignment** for global or local pairwise alignment.
5. Paste the contents of `data/example_blast.tsv` into **BLAST Results** and select Tabular TSV.

The app exports analysis and BLAST tables to `outputs/*.csv`. Downloads are also provided in the browser.

## How tools connect

- **Biopython `SeqIO`** reads and validates FASTA/FASTQ.
- **Biopython `Seq`** supports reverse complement and translation operations.
- **Biopython `Align.PairwiseAligner`** performs pairwise alignments.
- **Biopython `Bio.Blast.NCBIXML`** parses NCBI XML.
- **Pandas** normalizes BLAST and statistics tables.
- **Matplotlib** creates publication-style composition and hit charts.
- **OpenAI-compatible API** receives only the user's derived summary/context and optional sequence statistics; it does not execute bioinformatics operations. Computations remain deterministic and local.
- **Streamlit** is the browser interface.

## Validation and limitations

Input symbols are restricted. FASTQ quality scores are retained by Biopython. ORFs are computational predictions: “ATG” start codons, in-frame stop codons, and the configured minimum length are the only rules. Alternative start codons, introns, promoter context, frameshift, and experimental evidence are not considered. BLAST identity does not by itself prove homology or function.

## Testing

```powershell
python -m pytest -q
```

## Startup performance

The app uses lazy provider initialization:

- Ollama is not contacted during startup or tab switching.
- The external OpenAI SDK is imported only for an external-provider request.
- Matplotlib is imported only when a chart is created.
- Uploaded FASTA/FASTQ parsing and BLAST/alignment results are cached across
  Streamlit reruns.
- Sequence analysis, chat history, and provider settings remain in session state.
- Ollama requests use `OLLAMA_TIMEOUT_SECONDS` (default 30 seconds).

## Extending for metagenomics

Add an adapter module for paired FASTQ and taxonomic assignment tools rather than placing it in the UI. Recommended next steps:

1. Integrate demultiplexing and quality filtering (Fastp or DADA2 through a controlled subprocess adapter).
2. Use a manifest with sample IDs, read pairs, sequencing platform, and kit metadata.
3. Deduplicate reads and generate ASVs or OTUs with documented parameters.
4. Store sample/feature tables with Pandas or a database.
5. Add an abundance table, rarefaction/diversity page, and per-sample composition plots.
6. Compare taxa and functions across groups using version-pinned statistics.
7. Record software versions, parameters, random seeds, and input checksums in a run manifest for reproducibility.
