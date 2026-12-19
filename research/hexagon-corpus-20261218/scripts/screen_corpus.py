#!/usr/bin/env python3
"""Screen the Hexagon works catalog for work bearing on the lab's ECDLP program.

Input : works.jsonl from crawl_hexagon.py (one API record per line).
Output: corpus-profile.json (aggregates), screened.json (scored hits).

Buckets are weighted by how directly they touch a stage of the lab's own cost
model (factor base -> decomposition -> solver -> linear algebra -> transfer).
The generic word "integral" is deliberately NOT a pattern: in a math.AG-heavy
corpus it matches ~600 works for algebro-geometric reasons and carries no
signal about the ECDLP pipeline.
"""
import json, re, collections, sys, pathlib

PATS = [
 ("ecdlp",      10, r"\b(ECDLP|elliptic[- ]curve discrete log|discrete logarithms? (?:on|in) (?:an? )?elliptic)"),
 ("indexcalc",   9, r"\bindex calculus|summation polynomial|Semaev|decomposition attack"),
 ("groebner",    8, r"\bGr(?:ö|oe|\\\"o)bner|\bF4 algorithm|\bF5 algorithm|solving degree|last fall degree|degree of regularity|Macaulay matrix|\bXL algorithm"),
 ("ffdlog",      7, r"discrete logarithm.{0,80}(finite field|binary field|\bF_?\{?[qp]|characteristic)|deterministic.{0,40}discrete logarithm"),
 ("rho",         7, r"Pollard(?:'s)? rho|baby[- ]step giant[- ]step|kangaroo method|distinguished points"),
 ("nets",        6, r"elliptic net|elliptic divisibility|division polynomial"),
 ("dlog",        5, r"\bdiscrete logarithm"),
 ("thetagauss",  5, r"theta function|Gaussian sum|Poisson summation|lattice enumeration"),
 ("transfer",    5, r"\b(MOV|Frey[- ]R(?:ü|ue)ck)\b|Weil descent|cover attack|GHS attack|Weil pairing|Tate pairing"),
 ("isogeny",     3, r"\bisogen"),
 ("pointcount",  4, r"point count|Schoof|\bSEA algorithm"),
 ("lattice",     4, r"\bLLL\b|\bBKZ\b|Coppersmith|lattice reduction|shortest vector"),
 ("hyperell",    4, r"hyperelliptic|genus[- ]2 |genus two "),
 ("factoring",   3, r"integer factor|number field sieve|quadratic sieve"),
 ("crypto",      3, r"\bcryptanalys|\bcryptograph|post[- ]quantum"),
 ("fastarith",   4, r"fast multiplication|subquadratic|matrix multiplication exponent|asymptotically faster|exponential speedup|faster algorithm"),
]
COMP = [(b, w, re.compile(p, re.I)) for b, w, p in PATS]

def text_of(w):
    msc = " ".join(c.get("code", "") if isinstance(c, dict) else str(c) for c in (w.get("mscCodes") or []))
    return "\n".join([w.get("title") or "", w.get("abstract") or "",
                      " ".join(w.get("tags") or []), msc,
                      w.get("subject") or "", " ".join(w.get("crossListSubjects") or [])])

def main(src, outdir):
    W = [json.loads(l) for l in open(src)]
    out = pathlib.Path(outdir)

    dates = [w["publishedAt"][:10] for w in W if w.get("publishedAt")]
    pages = sorted(w.get("pageCount") or 0 for w in W)
    profile = {
      "source": "https://hexagonmath.org/api/v1/works",
      "works": len(W),
      "published_from": min(dates), "published_to": max(dates),
      "by_month": dict(sorted(collections.Counter(d[:7] for d in dates).items())),
      # month -> human-understanding label -> count, so the figures need no other input
      "by_month_human_understanding": {
          m: dict(sorted(collections.Counter(
              (w.get("humanUnderstanding") or "none")
              for w in W if (w.get("publishedAt") or "")[:7] == m).items()))
          for m in sorted({d[:7] for d in dates})},
      "by_primary_subject": dict(collections.Counter(w.get("subject") for w in W).most_common()),
      "authorship_mode": dict(collections.Counter(w.get("authorshipMode") for w in W)),
      "human_understanding": dict(collections.Counter(w.get("humanUnderstanding") for w in W)),
      "page_count": {"median": pages[len(pages)//2], "max": pages[-1],
                     "total": sum(pages)},
      "with_arxiv_id": sum(1 for w in W if w.get("arxivId")),
      "with_doi": sum(1 for w in W if w.get("doi")),
      "declared_tools": dict(collections.Counter(
          t.get("name") for w in W for t in (w.get("tools") or []) if t.get("name")).most_common(20)),
    }
    (out / "corpus-profile.json").write_text(json.dumps(profile, indent=1, ensure_ascii=False) + "\n")

    rows = []
    for w in W:
        t = text_of(w); score = 0; hits = []
        for b, wt, rx in COMP:
            if rx.search(t):
                score += wt; hits.append(b)
        if score >= 7:
            rows.append((score, hits, w))
    rows.sort(key=lambda r: (-r[0], r[2]["identifier"]))
    keep = ("identifier", "title", "subject", "crossListSubjects", "mscCodes", "tags",
            "authorshipMode", "humanUnderstanding", "sponsorName", "orcid",
            "versionNumber", "publishedAt", "pageCount", "license", "tools", "abstract")
    (out / "screened.json").write_text(json.dumps(
        [dict({"score": s, "buckets": h}, **{k: w.get(k) for k in keep}) for s, h, w in rows],
        indent=1, ensure_ascii=False) + "\n")
    print(f"{len(W)} works; {len(rows)} scored >= 7")
    print("buckets:", dict(collections.Counter(b for _, h, _ in rows for b in h).most_common()))
    return profile, rows

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "works.jsonl",
         sys.argv[2] if len(sys.argv) > 2 else ".")
