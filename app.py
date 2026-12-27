import os
import streamlit as st

from bioagent.alignment import align_pairwise
from bioagent.analysis import basic_statistics, find_orfs, gc_content
from bioagent.blast import parse_blast_tabular, parse_blast_xml
from bioagent.export import export_csv
from bioagent.io_utils import (
    SequenceInputError,
    infer_format,
    parse_pasted_sequences,
    read_sequence_bytes,
    validate_dna,
    validate_protein,
)
from bioagent.llm import (
    LLMIntegrationError,
    generate_chat_response,
    generate_interpretation,
    get_llm_provider,
)
from bioagent.plotting import plot_blast_hits, plot_sequence_composition


@st.cache_data(show_spinner=False)
def parse_uploaded_sequence(filename: str, content: bytes) -> list[dict]:
    """Cache uploaded file parsing across Streamlit reruns."""
    records = read_sequence_bytes(content, filename)
    return [
        {
            "id": record.id,
            "length": len(record.seq),
            "description": record.description,
            "sequence": str(record.seq),
            "quality": record.letter_annotations.get("phred_quality", []),
        }
        for record in records
    ]


@st.cache_data(show_spinner=False)
def parse_cached_blast(blast_format: str, blast_text: str):
    """Cache identical BLAST parsing across Streamlit reruns."""
    return (
        parse_blast_tabular(blast_text)
        if blast_format == "Tabular TSV"
        else parse_blast_xml(blast_text)
    )


@st.cache_data(show_spinner=False)
def run_cached_alignment(seq1: str, seq2: str, mode: str) -> list[str]:
    """Cache pairwise alignment results for identical inputs."""
    return align_pairwise(seq1, seq2, mode)


st.set_page_config(page_title="Bioinformatics AI Agent", layout="wide")
st.title("Bioinformatics AI Agent")
st.caption("Sequence analysis, BLAST interpretation, and reproducible export")

tab_file, tab_analysis, tab_align, tab_blast, tab_assistant = st.tabs(
    ["Sequence Files", "Sequence Analysis", "Alignment", "BLAST Results", "AI Assistant"]
)

if "analysis_context" not in st.session_state:
    st.session_state["analysis_context"] = {}
if "chat_history" not in st.session_state:
    st.session_state["chat_history"] = []
if "llm_provider" not in st.session_state:
    st.session_state["llm_provider"] = get_llm_provider()
if "ollama_model" not in st.session_state:
    st.session_state["ollama_model"] = os.getenv("OLLAMA_MODEL", "llama3.2")
if "ollama_base_url" not in st.session_state:
    st.session_state["ollama_base_url"] = os.getenv(
        "OLLAMA_BASE_URL", "http://localhost:11434"
    )

with tab_file:
    import pandas as pd

    uploaded = st.file_uploader("Upload FASTA or FASTQ", type=["fa", "fas", "fasta", "fq", "fastq"])
    if uploaded:
        try:
            parsed_records = parse_uploaded_sequence(
                uploaded.name,
                uploaded.getvalue(),
            )
            st.success(f"Validated {len(parsed_records)} sequence record(s).")
            rows = []
            for record in parsed_records:
                row = {
                    "id": record["id"],
                    "length": record["length"],
                    "description": record["description"],
                }
                if infer_format(uploaded.name) == "fasta":
                    sequence = record["sequence"]
                    row["gc_percent"] = (
                        round(gc_content(sequence), 2)
                        if set(sequence) <= set("ACGTNRYSWKMBDHV")
                        else "N/A"
                    )
                else:
                    qualities = record["quality"]
                    row["mean_quality"] = round(sum(qualities) / len(qualities), 2) if qualities else "N/A"
                rows.append(row)
            st.dataframe(pd.DataFrame(rows), use_container_width=True)
        except (SequenceInputError, Exception) as exc:
            st.error(str(exc))

with tab_analysis:
    import pandas as pd

    col1, col2 = st.columns([2, 1])
    with col1:
        sequence_type = st.radio("Sequence type", ["DNA", "Protein"], horizontal=True)
        raw_sequence = st.text_area(
            "Paste a sequence or FASTA-formatted input",
            height=180,
            placeholder=">my_sequence\nATG CGT\nacg taa",
            help="Spaces, tabs, and line breaks are removed. FASTA headers are preserved as identifiers.",
        )
    with col2:
        min_orf = st.number_input("Minimum ORF length (nt)", 3, 10000, 30, 1)
    if st.button("Analyze sequence", type="primary"):
        try:
            pasted_records = parse_pasted_sequences(raw_sequence, sequence_type)
            if len(pasted_records) > 1:
                record_labels = [
                    record.identifier or f"record_{index}"
                    for index, record in enumerate(pasted_records, start=1)
                ]
                selected_label = st.selectbox(
                    "Select FASTA record",
                    record_labels,
                    help="Each FASTA record is analyzed independently.",
                )
                selected_index = record_labels.index(selected_label)
                pasted_record = pasted_records[selected_index]
            else:
                pasted_record = pasted_records[0]

            sequence = pasted_record.sequence
            if pasted_record.identifier:
                st.caption(
                    f"Identifier: **{pasted_record.identifier}**"
                    + (f" — {pasted_record.description}" if pasted_record.description else "")
                )

            if sequence_type == "DNA":
                stats = basic_statistics(sequence, "DNA")
                orfs = find_orfs(sequence, int(min_orf))
                st.metric("GC content", f"{stats['gc_percent']:.2f}%")
                st.metric("Length", f"{stats['length']} nt")
                st.write("Base counts:", stats["counts"])
                st.subheader("Open reading frames")
                st.dataframe(pd.DataFrame(orfs), use_container_width=True)
            else:
                stats = basic_statistics(sequence, "Protein")
                orfs = []
                st.metric("Length", f"{stats['length']} aa")
                st.write("Residue counts:", stats["counts"])

            fig = plot_sequence_composition(sequence)
            st.pyplot(fig)
            analysis_frame = pd.DataFrame(orfs if orfs else [stats])
            report_lines = [
                "Bioinformatics Analysis Report",
                f"Sequence identifier: {pasted_record.identifier or 'pasted_sequence'}",
                f"Sequence type: {sequence_type}",
                f"Normalized length: {stats['length']}",
                f"Statistics: {stats}",
                f"ORF predictions: {orfs}",
            ]
            st.session_state["analysis_context"] = {
                "sequence_identifier": pasted_record.identifier or "pasted_sequence",
                "sequence_type": sequence_type,
                "statistics": stats,
                "orf_predictions": orfs,
                "note": "These values are locally calculated. ORF predictions require biological validation.",
            }
            st.session_state["analysis_report"] = "\n".join(report_lines)
            st.session_state["analysis_csv"] = analysis_frame.to_csv(index=False)

            st.download_button(
                "Download analysis CSV",
                data=st.session_state["analysis_csv"],
                file_name="sequence_analysis.csv",
                mime="text/csv",
            )
            st.download_button(
                "Download analysis report",
                data=st.session_state["analysis_report"],
                file_name="sequence_analysis_report.txt",
                mime="text/plain",
            )
            st.info("Analysis results were saved and can be sent to the AI Assistant.")

            context = (
                f"Explain these results simply: sequence type={sequence_type}; "
                f"statistics={stats}; detected_ORFs={orfs[:20]}. "
                "Mention that ORFs are computational predictions and need experimental validation."
            )
            if st.button("Generate plain-language interpretation"):
                try:
                    with st.spinner("Asking the configured LLM..."):
                        st.info(generate_interpretation(
                            context,
                            provider=st.session_state["llm_provider"],
                            ollama_model=st.session_state["ollama_model"],
                            ollama_base_url=st.session_state["ollama_base_url"],
                        ))
                except LLMIntegrationError as exc:
                    st.error(str(exc))
        except SequenceInputError as exc:
            st.error(str(exc))

with tab_align:
    col1, col2 = st.columns(2)
    with col1:
        seq1 = st.text_area("Sequence 1", key="seq1")
    with col2:
        seq2 = st.text_area("Sequence 2", key="seq2")
    mode = st.selectbox("Alignment mode", ["global", "local"])
    if st.button("Run pairwise alignment"):
        try:
            alignments = run_cached_alignment(seq1, seq2, mode)
            for alignment in alignments:
                st.code(alignment)
        except (SequenceInputError, Exception) as exc:
            st.error(str(exc))

with tab_blast:
    import pandas as pd

    blast_format = st.radio("BLAST format", ["Tabular TSV", "NCBI XML"], horizontal=True)
    blast_text = st.text_area("Paste BLAST output", height=240)
    if st.button("Parse BLAST results"):
        try:
            frame = parse_cached_blast(blast_format, blast_text)
            if frame.empty:
                st.warning("No BLAST hits were found.")
            else:
                st.dataframe(frame, use_container_width=True)
                st.pyplot(plot_blast_hits(frame))
                output = export_csv(frame, "outputs/blast_results.csv")
                st.success(f"Exported: {output}")
                st.download_button(
                    "Download BLAST CSV",
                    data=frame.to_csv(index=False),
                    file_name="blast_results.csv",
                    mime="text/csv",
                )
                st.session_state["analysis_context"]["blast_results"] = {
                    "hit_count": len(frame),
                    "top_hits": frame.head(10).to_dict(orient="records"),
                    "note": "These BLAST hits are locally parsed user-provided data.",
                }
                context = (
                    f"Summarize these BLAST results for a biology researcher in simple scientific language. "
                    f"Top rows={frame.head(10).to_dict(orient='records')}. "
                    "Distinguish similarity from homology, explain E-values, and avoid clinical conclusions."
                )
                if st.button("Interpret BLAST results"):
                    try:
                        st.info(generate_interpretation(
                            context,
                            provider=st.session_state["llm_provider"],
                            ollama_model=st.session_state["ollama_model"],
                            ollama_base_url=st.session_state["ollama_base_url"],
                        ))
                    except LLMIntegrationError as exc:
                        st.error(str(exc))
        except Exception as exc:
            st.error(f"Could not parse BLAST results: {exc}")

with tab_assistant:
    st.subheader("AI Assistant")
    st.caption(
        "The assistant uses only locally calculated analysis context that you choose to share. "
        "Do not enter names, patient information, or confidential sequence data."
    )

    provider_options = ["Ollama (local)", "External API"]
    provider_labels = {"Ollama (local)": "ollama", "External API": "external"}
    default_label = (
        "Ollama (local)"
        if st.session_state["llm_provider"] == "ollama"
        else "External API"
    )
    selected_label = st.selectbox(
        "AI provider",
        provider_options,
        index=provider_options.index(default_label),
        help="Ollama runs locally and does not require an API key.",
    )
    st.session_state["llm_provider"] = provider_labels[selected_label]

    if st.session_state["llm_provider"] == "ollama":
        st.session_state["ollama_base_url"] = st.text_input(
            "Ollama server URL",
            value=st.session_state["ollama_base_url"],
        )
        st.session_state["ollama_model"] = st.text_input(
            "Ollama model",
            value=st.session_state["ollama_model"],
            help="Example: llama3.2, mistral, or llama3.1.",
        )
    elif not os.getenv("LLM_API_KEY"):
        st.warning(
            "External API is selected but LLM_API_KEY is not configured. "
            "Choose Ollama or set the external API environment variable."
        )

    context = st.session_state["analysis_context"]
    if context:
        with st.expander("Available local analysis context"):
            st.json(context)
        send_context = st.checkbox(
            "Send available analysis context with my next question",
            value=True,
        )
    else:
        send_context = False
        st.info("Run a sequence analysis or parse BLAST results to add local context.")

    for message in st.session_state["chat_history"]:
        with st.chat_message(message["role"]):
            st.markdown(message["content"])

    prompt = st.chat_input("Ask a bioinformatics question")
    if prompt:
        st.session_state["chat_history"].append({"role": "user", "content": prompt})
        with st.chat_message("user"):
            st.markdown(prompt)

        try:
            with st.chat_message("assistant"):
                with st.spinner("Consulting the configured AI API..."):
                    answer = generate_chat_response(
                        st.session_state["chat_history"],
                        context if send_context else None,
                        provider=st.session_state["llm_provider"],
                        ollama_model=st.session_state["ollama_model"],
                        ollama_base_url=st.session_state["ollama_base_url"],
                    )
                st.markdown(answer)
            st.session_state["chat_history"].append(
                {"role": "assistant", "content": answer}
            )
        except LLMIntegrationError as exc:
            st.error(str(exc))

    if st.button("Clear chat history"):
        st.session_state["chat_history"] = []
        st.rerun()
