"""Sign the unsigned proofs of one pcc claim and reference the signatures.

A proof whose artifact carries no keyring signature leaves the claim
not_covered ("independence needs a keyring signature"), however well the
underlying artifact verifies. This script closes that gap for the verifier:
for each unsigned proof of a claim whose artifact exists and hashes to its
pin, it signs the artifact with the CI key -- under the subject kind the
matching pcc.verify_* function expects -- and writes the signature reference
into the claim's proof entry. Kinds with no signature concept (lean,
certificate, zk-certificate, execution) are reported and skipped; a claim
that does not validate, an artifact that misses its pin, or a missing file
is skipped, never forced.

It never appends to the ledger and never signs verdicts: run ``pcc verdict``
afterwards (the pcc-gate sign job does both). The claim file is rewritten in
the repository's exact JSON dialect (indent=1, sort_keys=True, trailing
newline), so a diff shows only the signature references.

    python3 tools/pcc/sign_proofs.py --sign-key KEYFILE --key-id ID CLAIM_ID
        [--dry-run] [--json] [--flip-only]

--flip-only applies the sign job's landing policy: sign only a claim whose
verdict the signatures could actually flip -- kind measurement or speedup
carrying both a replay and a recompute proof, the two minimum-proof groups
that kind needs. Everything else is reported and left untouched.

It lives beside the shared-code lock rather than inside it: tools/pcc/pcc.py
is byte-identical across the lab repositories, so lab-specific extensions
are companion scripts (the prepare_* pattern) and import pcc for its
primitives.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pcc  # noqa: E402

# proof kind -> signature subject kind, exactly what pcc.verify_* checks for.
SIGN_SUBJECT_KINDS = {
    "replay": "replay-certificate",
    "recompute": "validator-report",
}

# --flip-only: the kinds whose verdict a signature can flip, and the proof
# kinds they must carry (their MINIMUM_PROOFS groups) for the flip to happen.
FLIPPABLE_KINDS = ("measurement", "speedup")
FLIPPABLE_PROOF_KINDS = ("replay", "recompute")


def proof_artifact(proof: dict[str, Any]) -> tuple[Any, Any, str | None]:
    """(artifact path, pinned sha256, signature subject kind) for a proof entry
    that can carry a keyring signature; (None, None, None) for a kind with no
    signature concept."""
    kind = proof.get("kind")
    if kind in SIGN_SUBJECT_KINDS:
        return proof.get("path"), proof.get("sha256"), SIGN_SUBJECT_KINDS[kind]
    if kind == "attestation":
        subj = proof.get("subject") if "subject" in proof else proof
        return subj.get("path"), subj.get("sha256"), str(proof.get("subject_kind", "artifact"))
    return None, None, None


def is_flippable(claim: dict[str, Any]) -> bool:
    """True when signing this claim's proofs could move its verdict to pass:
    a measurement/speedup claim must carry both minimum-proof groups."""
    if claim.get("kind") not in FLIPPABLE_KINDS:
        return False
    kinds = {pr.get("kind") for pr in claim.get("proofs") or []}
    return all(k in kinds for k in FLIPPABLE_PROOF_KINDS)


def sign_claim_proofs(repo: Path, claim_id: str, secret: bytes, key_id: str,
                      dry_run: bool = False, flip_only: bool = False) -> dict[str, Any]:
    path = repo / pcc.CLAIMS_DIR / f"{claim_id}.json"
    if not path.is_file():
        raise pcc.PccError(f"no claim {claim_id}")
    claim = pcc.load_json(path)
    reasons: list[str] = []
    if not pcc.validate_claim(claim, reasons):
        raise pcc.PccError(f"claim {claim_id} is not valid: {'; '.join(reasons)}")
    if flip_only and not is_flippable(claim):
        return {"claim_id": claim_id, "dry_run": dry_run, "would_change": False, "changed": False,
                "policy": "flip-only: verdict cannot flip for this claim; left untouched",
                "claim_sha256": pcc.claim_digest(claim), "signed": [], "skipped": []}
    before = pcc.claim_digest(claim)
    signed: list[dict[str, str]] = []
    skipped: list[dict[str, str]] = []
    cache: dict[tuple[str, str], str] = {}
    repo_resolved = repo.resolve()
    for pr in claim.get("proofs") or []:
        kind = str(pr.get("kind"))
        if pr.get("signature") is not None:
            skipped.append({"proof": kind, "reason": "proof already references a signature"})
            continue
        apath, pin, subject_kind = proof_artifact(pr)
        if apath is None:
            skipped.append({"proof": kind, "reason": "no signature concept for this proof kind"})
            continue
        if not isinstance(apath, str) or not apath:
            skipped.append({"proof": kind, "reason": "no artifact path"})
            continue
        p = (repo_resolved / apath).resolve()
        if not p.is_relative_to(repo_resolved):
            skipped.append({"proof": kind, "reason": f"artifact {apath} escapes the repository"})
            continue
        if not p.is_file():
            skipped.append({"proof": kind, "reason": f"artifact {apath} does not exist"})
            continue
        if not isinstance(pin, str) or pcc.sha256_file(p) != pin:
            skipped.append({"proof": kind, "reason": f"artifact {apath} does not hash to its pin"})
            continue
        cache_key = (str(p), str(subject_kind))
        if cache_key in cache:
            sig_rel = cache[cache_key]
        else:
            sig = pcc.make_signature(secret, key_id, str(subject_kind), pcc.sha256_file(p))
            target = p.with_name(p.name.rsplit(".", 1)[0] + ".sig.json")
            if not dry_run:
                target.write_text(json.dumps(sig, indent=1, sort_keys=True) + "\n", encoding="utf-8")
            sig_rel = target.relative_to(repo).as_posix()
            cache[cache_key] = sig_rel
        if not dry_run:
            pr["signature"] = {"path": sig_rel}
        signed.append({"proof": kind, "artifact": apath, "subject_kind": str(subject_kind),
                       "signature": sig_rel})
    would_change = bool(signed)
    if would_change and not dry_run:
        path.write_text(json.dumps(claim, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return {"claim_id": claim_id, "dry_run": dry_run, "would_change": would_change,
            "changed": would_change and not dry_run,
            "claim_sha256_before": before, "claim_sha256_after": pcc.claim_digest(claim),
            "signed": signed, "skipped": skipped}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="sign_proofs", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", type=Path, default=None, help="repository root (default: the enclosing git root)")
    ap.add_argument("claim_id")
    ap.add_argument("--sign-key", type=Path, required=True)
    ap.add_argument("--key-id", required=True)
    ap.add_argument("--dry-run", action="store_true", help="report what would be signed; write nothing")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--flip-only", action="store_true",
                    help="sign only a claim whose verdict the signatures could flip (the sign job's policy)")
    a = ap.parse_args(argv)
    repo = (a.repo or pcc.repo_root()).resolve()
    secret = pcc.read_secret(a.sign_key)
    try:
        report = sign_claim_proofs(repo, a.claim_id, secret, a.key_id, a.dry_run, a.flip_only)
    except pcc.PccError as e:
        print(f"sign-proofs: {e}", file=sys.stderr)
        return 3
    if a.json:
        print(json.dumps(report, indent=1, sort_keys=True))
    else:
        tag = "would sign" if report["dry_run"] else "signed"
        for s in report["signed"]:
            print(f"{tag}: {s['proof']} {s['artifact']} -> {s['signature']} (subject {s['subject_kind']})")
        for s in report["skipped"]:
            print(f"skipped: {s['proof']}: {s['reason']}")
        if "policy" in report:
            print(f"claim {report['claim_id']}: {report['policy']}")
        else:
            verb = "nothing written (dry run)" if report["dry_run"] else "claim rewritten"
            print(f"claim {report['claim_id']}: {len(report['signed'])} signed, "
                  f"{len(report['skipped'])} skipped; {verb}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except pcc.PccError as e:
        print(f"sign-proofs: {e}", file=sys.stderr)
        sys.exit(3)
