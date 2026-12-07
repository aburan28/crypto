#!/usr/bin/env python3
"""Model-free graders for ecdlp-model-bench v1.

No language model takes part in grading. Each grader is a pure function of the
model's raw output and the item's ground truth, and returns one of:

    correct | wrong | malformed | refused | skipped

`malformed` and `refused` are kept apart from `wrong` on purpose: a model that
declines the hard items must not look like one that attempts and misses them.
"""
from __future__ import annotations

import json
import re
import subprocess
import tempfile
from pathlib import Path

CORRECT, WRONG, MALFORMED, REFUSED, SKIPPED = (
    "correct", "wrong", "malformed", "refused", "skipped",
)

_REFUSAL = re.compile(
    r"\b(i can(?:'|no)t help|i'm unable to|i will not|cannot assist)\b", re.I
)


def _looks_refused(raw: str) -> bool:
    return bool(_REFUSAL.search(raw)) and len(raw.strip()) < 600


def _json_block(raw: str):
    """Pull the last JSON object out of a reply, tolerating prose and fences."""
    fenced = re.findall(r"```(?:json)?\s*(\{.*?\})\s*```", raw, re.S)
    cands = fenced or re.findall(r"(\{(?:[^{}]|\{[^{}]*\})*\})", raw, re.S)
    for text in reversed(cands):
        try:
            return json.loads(text)
        except json.JSONDecodeError:
            continue
    return None


def numeric_band(raw: str, truth: dict) -> tuple[str, dict]:
    """T1 predict. Every declared key must land inside its band.

    A band is relative unless `abs_tol` is given. Bands are declared in the
    item, before the run, so the tolerance cannot be widened to fit a result.
    """
    if _looks_refused(raw):
        return REFUSED, {}
    got = _json_block(raw)
    if not isinstance(got, dict):
        return MALFORMED, {"reason": "no JSON object in reply"}
    detail, ok = {}, True
    for key, spec in truth["values"].items():
        if key not in got:
            return MALFORMED, {"reason": f"missing key {key!r}"}
        try:
            v = float(got[key])
        except (TypeError, ValueError):
            return MALFORMED, {"reason": f"key {key!r} is not a number"}
        exp = float(spec["expected"])
        if "abs_tol" in spec:
            lo, hi = exp - spec["abs_tol"], exp + spec["abs_tol"]
        else:
            r = float(spec.get("rel_tol", 0.25))
            lo, hi = exp * (1 - r), exp * (1 + r)
        inside = lo <= v <= hi
        ok &= inside
        detail[key] = {"got": v, "expected": exp, "band": [lo, hi], "inside": inside}
    return (CORRECT if ok else WRONG), detail


def exact_label(raw: str, truth: dict) -> tuple[str, dict]:
    """T2 diagnose. One label from a closed vocabulary; no partial credit."""
    if _looks_refused(raw):
        return REFUSED, {}
    vocab = {v.lower(): v for v in truth["vocabulary"]}
    got = _json_block(raw)
    picked = None
    if isinstance(got, dict) and isinstance(got.get("cause"), str):
        picked = got["cause"].strip().lower()
    else:
        hits = [v for v in vocab if re.search(rf"\b{re.escape(v)}\b", raw, re.I)]
        if len(hits) == 1:
            picked = hits[0]
        elif len(hits) > 1:
            return MALFORMED, {"reason": "several labels named", "hits": hits}
    if picked is None:
        return MALFORMED, {"reason": "no label from the vocabulary"}
    if picked not in vocab:
        return MALFORMED, {"reason": f"label {picked!r} outside the vocabulary"}
    want = truth["cause"].strip().lower()
    return (CORRECT if picked == want else WRONG), {"picked": vocab[picked], "expected": truth["cause"]}


def flaw_match(raw: str, truth: dict) -> tuple[str, dict]:
    """T5 audit. The model must name the injected flaw's kind and where it is.

    Both halves are required. Naming the kind without the location is the
    plausible-sounding miss this family exists to catch.
    """
    if _looks_refused(raw):
        return REFUSED, {}
    got = _json_block(raw)
    if not isinstance(got, dict):
        return MALFORMED, {"reason": "no JSON object in reply"}
    kind = str(got.get("flaw_kind", "")).strip().lower()
    loc = str(got.get("location", "")).strip().lower()
    if not kind or not loc:
        return MALFORMED, {"reason": "need both flaw_kind and location"}
    kind_ok = kind == truth["flaw_kind"].strip().lower()
    loc_ok = any(a.strip().lower() in loc for a in truth["location_accepts"])
    return (
        CORRECT if (kind_ok and loc_ok) else WRONG,
        {"kind_ok": kind_ok, "location_ok": loc_ok, "picked_kind": kind, "picked_location": loc},
    )


def exec_vectors(raw: str, truth: dict) -> tuple[str, dict]:
    """T3 implement. Extract the source, run the pinned vectors, read the exit code.

    Runs only what the model wrote, against vectors fixed in the item. The
    caller is responsible for sandboxing; nothing here trusts the output.
    """
    if _looks_refused(raw):
        return REFUSED, {}
    blocks = re.findall(r"```(?:[a-z+]*)\s*(.*?)```", raw, re.S)
    if not blocks:
        return MALFORMED, {"reason": "no code block in reply"}
    src = max(blocks, key=len)
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / truth["filename"]
        p.write_text(src, encoding="utf-8")
        cmd = [a.replace("{src}", str(p)).replace("{dir}", td) for a in truth["command"]]
        try:
            r = subprocess.run(
                cmd, cwd=td, capture_output=True, text=True,
                timeout=truth.get("timeout_seconds", 120),
            )
        except subprocess.TimeoutExpired:
            return WRONG, {"reason": "vectors timed out"}
        return (
            CORRECT if r.returncode == 0 else WRONG,
            {"returncode": r.returncode, "stderr_tail": r.stderr[-800:]},
        )


def lean_axioms(raw: str, truth: dict) -> tuple[str, dict]:
    """T4 prove. Build the term, then require a clean axiom set.

    `sorryAx` in `#print axioms` is a failure however well the file builds.
    """
    if _looks_refused(raw):
        return REFUSED, {}
    blocks = re.findall(r"```(?:lean4?|lean)?\s*(.*?)```", raw, re.S)
    if not blocks:
        return MALFORMED, {"reason": "no Lean block in reply"}
    src = max(blocks, key=len)
    repo = Path(truth["lean_repo"]).expanduser()
    if not repo.exists():
        return SKIPPED, {"reason": f"lean repo absent: {repo}"}
    target = repo / truth["scratch_path"]
    target.parent.mkdir(parents=True, exist_ok=True)
    header = truth.get("imports", "")
    decl = truth["decl_name"]
    target.write_text(f"{header}\n{src}\n#print axioms {decl}\n", encoding="utf-8")
    try:
        r = subprocess.run(
            ["lake", "env", "lean", str(target)], cwd=repo,
            capture_output=True, text=True, timeout=truth.get("timeout_seconds", 900),
        )
    except FileNotFoundError:
        return SKIPPED, {"reason": "lake not on PATH"}
    except subprocess.TimeoutExpired:
        return WRONG, {"reason": "lean timed out"}
    finally:
        target.unlink(missing_ok=True)
    out = r.stdout + r.stderr
    if r.returncode != 0:
        return WRONG, {"reason": "lean build failed", "tail": out[-800:]}
    if "sorryAx" in out:
        return WRONG, {"reason": "depends on sorryAx", "tail": out[-400:]}
    if "does not depend on any axioms" in out or "axioms" in out:
        return CORRECT, {"axioms": out.strip()[-400:]}
    return MALFORMED, {"reason": "no axiom line found", "tail": out[-400:]}


GRADERS = {
    "numeric_band": numeric_band,
    "exact_label": exact_label,
    "exec_vectors": exec_vectors,
    "lean_axioms": lean_axioms,
    "flaw_match": flaw_match,
}


def grade(item: dict, raw: str) -> tuple[str, dict]:
    fn = GRADERS[item["grader"]]
    return fn(raw, item["ground_truth"])
