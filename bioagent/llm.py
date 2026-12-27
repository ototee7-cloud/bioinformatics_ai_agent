import os
from typing import Iterable

import requests

try:
    from dotenv import load_dotenv
except ImportError:
    load_dotenv = None

if load_dotenv:
    load_dotenv()


class LLMIntegrationError(RuntimeError):
    """Raised when an external LLM request cannot be completed."""


def get_llm_provider() -> str:
    """Return the configured provider, defaulting to local Ollama."""
    provider = os.getenv("LLM_PROVIDER", "ollama").strip().lower()
    return provider if provider in {"ollama", "external"} else "ollama"


def _system_prompt() -> str:
    return (
        "You are a cautious bioinformatics assistant. Explain findings in simple scientific "
        "language. State limitations, avoid unsupported claims, and do not diagnose disease. "
        "Never invent sequence values, statistics, or BLAST hits. Clearly separate locally "
        "calculated results from your interpretation."
    )


def _chat_messages(context: str) -> list[dict[str, str]]:
    return [
        {"role": "system", "content": _system_prompt()},
        {"role": "user", "content": context},
    ]


def _request_ollama(
    messages: list[dict[str, str]],
    model: str | None = None,
    base_url: str | None = None,
    timeout: float | None = None,
) -> str:
    url = (base_url or os.getenv("OLLAMA_BASE_URL", "http://localhost:11434")).rstrip("/")
    selected_model = model or os.getenv("OLLAMA_MODEL", "llama3.2")
    timeout = timeout or float(os.getenv("OLLAMA_TIMEOUT_SECONDS", "30"))
    try:
        response = requests.post(
            f"{url}/api/chat",
            json={
                "model": selected_model,
                "messages": messages,
                "stream": False,
                "options": {"temperature": 0.2},
            },
            timeout=timeout,
        )
        response.raise_for_status()
        payload = response.json()
        content = payload.get("message", {}).get("content", "")
        if not content:
            raise LLMIntegrationError(
                "Ollama returned an empty response. Check that the selected model is installed."
            )
        return content
    except requests.Timeout as exc:
        raise LLMIntegrationError(
            f"Ollama timed out at {url}. Check that Ollama is running and the model is loaded."
        ) from exc
    except requests.ConnectionError as exc:
        raise LLMIntegrationError(
            f"Ollama is unavailable at {url}. Start Ollama and verify the local server."
        ) from exc
    except requests.RequestException as exc:
        raise LLMIntegrationError(f"Ollama API request failed: {exc}") from exc
    except ValueError as exc:
        raise LLMIntegrationError("Ollama returned a malformed JSON response.") from exc


def generate_interpretation(
    context: str,
    provider: str | None = None,
    ollama_model: str | None = None,
    ollama_base_url: str | None = None,
) -> str:
    selected_provider = (provider or get_llm_provider()).strip().lower()
    messages = _chat_messages(context)
    if selected_provider == "ollama":
        return _request_ollama(messages, ollama_model, ollama_base_url)

    api_key = os.getenv("LLM_API_KEY")
    if not api_key:
        return "External AI unavailable: set LLM_API_KEY in your environment."
    try:
        # Import the SDK only for external-provider requests, keeping Ollama startup free.
        from openai import OpenAI

        client = OpenAI(
            api_key=api_key,
            base_url=os.getenv("LLM_BASE_URL", "https://api.openai.com/v1"),
            timeout=30.0,
        )
        response = client.chat.completions.create(
            model=os.getenv("LLM_MODEL", "gpt-4o-mini"),
            temperature=0.2,
            messages=[
                {"role": "system", "content":
                 "You are a cautious bioinformatics assistant. Explain findings in simple scientific language. "
                 "State limitations, avoid unsupported claims, and do not diagnose disease. "
                 "Never invent sequence values, statistics, or BLAST hits. "
                 "Clearly separate locally calculated results from your interpretation."},
                {"role": "user", "content": context},
            ],
        )
        return response.choices[0].message.content or ""
    except Exception as exc:
        raise LLMIntegrationError(
            f"LLM API request failed: {type(exc).__name__}: {exc}"
        ) from exc


def generate_chat_response(
    messages: Iterable[dict[str, str]],
    analysis_context: dict | None = None,
    provider: str | None = None,
    ollama_model: str | None = None,
    ollama_base_url: str | None = None,
) -> str:
    """Send a chat turn with optional locally calculated analysis context."""
    context_text = ""
    if analysis_context:
        context_text = (
            "\n\nAvailable locally calculated context (trusted facts):\n"
            f"{analysis_context}\n"
            "Do not add values that are absent from this context."
        )

    chat_messages = [
        {"role": "system", "content":
         "You are a bioinformatics assistant. Explain DNA, proteins, GC content, "
         "ORFs, translations, alignments, and BLAST results clearly. "
         "Use the supplied local analysis context as fact; never invent results. "
         "If data is missing, say so. Label inferences as interpretations and "
         "recommend appropriate validation. Do not provide medical diagnosis."}
    ]
    chat_messages.extend({"role": message["role"], "content": message["content"]}
                         for message in messages)
    chat_messages[-1]["content"] += context_text

    selected_provider = (provider or get_llm_provider()).strip().lower()
    if selected_provider == "ollama":
        return _request_ollama(chat_messages, ollama_model, ollama_base_url)

    api_key = os.getenv("LLM_API_KEY")
    if not api_key:
        return (
            "External AI is unavailable because LLM_API_KEY is not configured. "
            "Set it in your environment or select Ollama for local AI."
        )

    try:
        # Load the external SDK only after an external-provider chat is requested.
        from openai import OpenAI

        client = OpenAI(
            api_key=api_key,
            base_url=os.getenv("LLM_BASE_URL", "https://api.openai.com/v1"),
            timeout=30.0,
        )
        response = client.chat.completions.create(
            model=os.getenv("LLM_MODEL", "gpt-4o-mini"),
            temperature=0.2,
            messages=chat_messages,
        )
        return response.choices[0].message.content or ""
    except Exception as exc:
        raise LLMIntegrationError(
            f"LLM API request failed: {type(exc).__name__}: {exc}"
        ) from exc
