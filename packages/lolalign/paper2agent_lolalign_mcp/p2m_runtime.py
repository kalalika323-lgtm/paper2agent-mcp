"""Shared runtime for every paper MCP server built by p2m v2.

Every tool returns the unified envelope:
    {"status": "ok" | "error",
     "summary": "concise scientific summary for the calling agent",
     "outputs": {"<name>": "/absolute/path/to/file", ...},
     "metrics": {"<name>": number | str | list | dict, ...},
     "provenance": {"paper_doi": ..., "repository": ..., "commit": ..., "tool": ...}}
"""
import functools
import json
import time
import traceback
from pathlib import Path

_META_PATH = Path(__file__).resolve().parent / "p2m.json"
_META = json.loads(_META_PATH.read_text(encoding="utf-8")) if _META_PATH.exists() else {}


def package_dir() -> Path:
    return Path(__file__).resolve().parent


def output_dir(tool: str, requested: str | None = None) -> Path:
    """Directory for a tool's output files: caller's choice, else ./p2m_outputs/<tool>/<timestamp>."""
    d = Path(requested) if requested else Path.cwd() / "p2m_outputs" / tool / time.strftime("%Y%m%d-%H%M%S")
    d.mkdir(parents=True, exist_ok=True)
    return d.resolve()


def result(summary: str, outputs: dict | None = None, metrics: dict | None = None, status: str = "ok") -> dict:
    return {
        "status": status,
        "summary": summary,
        "outputs": {k: str(Path(v).resolve()) for k, v in (outputs or {}).items()},
        "metrics": metrics or {},
    }


def p2m_tool(fn):
    """Wraps a tool so exceptions return structured error envelopes and provenance is attached."""
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        t0 = time.time()
        try:
            out = fn(*args, **kwargs)
            if not isinstance(out, dict) or "status" not in out:
                out = result(str(out))
        except Exception as e:
            out = result(f"{type(e).__name__}: {e}", status="error")
            out["traceback"] = traceback.format_exc(limit=6)
        out["provenance"] = {
            "paper_doi": _META.get("paper", {}).get("doi"),
            "repository": _META.get("code", {}).get("repository"),
            "commit": _META.get("code", {}).get("commit"),
            "tool": fn.__name__,
            "runtime_sec": round(time.time() - t0, 3),
        }
        return out
    return wrapper
