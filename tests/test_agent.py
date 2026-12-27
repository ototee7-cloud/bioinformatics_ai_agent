import pandas as pd
import sys
import types
from pathlib import Path

from streamlit.testing.v1 import AppTest

from bioagent.analysis import basic_statistics, find_orfs, gc_content
from bioagent.blast import parse_blast_tabular
from bioagent.io_utils import (
    SequenceInputError,
    parse_pasted_sequences,
    validate_dna,
    validate_protein,
)
from bioagent.llm import (
    LLMIntegrationError,
    generate_chat_response,
    generate_interpretation,
)


def test_gc_content():
    assert gc_content("GCGCAT") == 66.66666666666667


def test_basic_statistics():
    stats = basic_statistics("ATGC", "DNA")
    assert stats["length"] == 4
    assert stats["gc_percent"] == 50.0


def test_orf_detection():
    orfs = find_orfs("CCCATGGGGTAA", min_length_nt=3)
    assert orfs
    assert any(orf["protein"] == "MG" for orf in orfs)


def test_sequence_validation():
    assert validate_dna("atgc") == "ATGC"
    assert validate_protein("MRY*") == "MRY*"
    try:
        validate_dna("ATGX")
    except SequenceInputError:
        pass
    else:
        raise AssertionError("Invalid DNA should raise SequenceInputError")


def test_multiline_dna_input():
    assert validate_dna("ATG\nCGT\t ACG") == "ATGCGTACG"


def test_multiline_dna_input_with_spaces():
    assert validate_dna(" atg cgt\r\nacg ") == "ATGCGTACG"


def test_lowercase_dna_input():
    assert validate_dna("acgt") == "ACGT"


def test_iupac_dna_codes():
    assert validate_dna("ACGTRYN") == "ACGTRYN"


def test_fasta_formatted_input_preserves_identifier():
    records = parse_pasted_sequences(
        ">sample_1 test sequence\nATG CGT\nacg taa",
        "DNA",
    )
    assert len(records) == 1
    assert records[0].identifier == "sample_1"
    assert records[0].description == "test sequence"
    assert records[0].sequence == "ATGCGTACGTAA"


def test_invalid_nucleotide_detection():
    try:
        validate_dna("ATG-X")
    except SequenceInputError as exc:
        assert "-" in str(exc)
        assert "invalid symbols" in str(exc)
    else:
        raise AssertionError("Invalid nucleotide should raise SequenceInputError")


def test_external_ai_assistant_without_api_key(monkeypatch):
    monkeypatch.delenv("LLM_API_KEY", raising=False)
    answer = generate_chat_response(
        [{"role": "user", "content": "Explain GC content"}],
        {"statistics": {"gc_percent": 50}},
        provider="external",
    )
    assert "LLM_API_KEY is not configured" in answer


def test_ollama_provider_without_api_key(monkeypatch):
    monkeypatch.delenv("LLM_API_KEY", raising=False)

    class MockResponse:
        def raise_for_status(self):
            return None

        def json(self):
            return {"message": {"content": "Ollama interpretation"}}

    monkeypatch.setattr(
        "bioagent.llm.requests.post",
        lambda *args, **kwargs: MockResponse(),
    )
    answer = generate_chat_response(
        [{"role": "user", "content": "Explain GC content"}],
        {"statistics": {"gc_percent": 50}},
        provider="ollama",
    )
    assert answer == "Ollama interpretation"


def test_external_provider(monkeypatch):
    monkeypatch.setenv("LLM_API_KEY", "test-key")

    class MockCompletions:
        def create(self, **kwargs):
            class MockChoice:
                message = type("Message", (), {"content": "External interpretation"})()

            class MockResponse:
                choices = [MockChoice()]

            return MockResponse()

    class MockClient:
        chat = type("Chat", (), {"completions": MockCompletions()})()

    mock_openai = types.ModuleType("openai")
    mock_openai.OpenAI = lambda **kwargs: MockClient()
    monkeypatch.setitem(sys.modules, "openai", mock_openai)
    answer = generate_interpretation("Explain 50 percent GC", provider="external")
    assert answer == "External interpretation"


def test_ollama_unavailable(monkeypatch):
    import requests

    def unavailable(*args, **kwargs):
        raise requests.ConnectionError("connection refused")

    monkeypatch.setattr("bioagent.llm.requests.post", unavailable)
    try:
        generate_chat_response(
            [{"role": "user", "content": "Explain ORFs"}],
            provider="ollama",
        )
    except LLMIntegrationError as exc:
        assert "Ollama is unavailable" in str(exc)
    else:
        raise AssertionError("Unavailable Ollama should raise LLMIntegrationError")


def test_initial_app_load_does_not_call_ollama(monkeypatch):
    def unexpected_request(*args, **kwargs):
        raise AssertionError("Ollama was contacted during initial page loading")

    monkeypatch.setattr("requests.post", unexpected_request)
    app = AppTest.from_file(Path(__file__).resolve().parent.parent / "app.py")
    app.run(timeout=20)
    assert not app.exception


def test_blast_tabular():
    text = "q\ts\t98\t50\t1\t0\t1\t50\t1\t50\t1e-10\t100"
    frame = parse_blast_tabular(text)
    assert isinstance(frame, pd.DataFrame)
    assert frame.iloc[0]["pident"] == 98
