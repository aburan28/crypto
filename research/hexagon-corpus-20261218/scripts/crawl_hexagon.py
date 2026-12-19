#!/usr/bin/env python3
"""Page the public Hexagon works API and save every record as JSONL."""
import json, time, urllib.request, urllib.parse, sys, pathlib

OUT = pathlib.Path("/tmp/claude-0/s/032058567748/scratchpad/hexingest/works.jsonl")
BASE = "https://hexagonmath.org/api/v1/works"
UA = "Mozilla/5.0 (research crawler)"

def get(url, tries=4):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))

cursor, n, pages, total = None, 0, 0, None
with OUT.open("w") as fh:
    while True:
        q = {"limit": "100"}
        if cursor:
            q["cursor"] = cursor
        d = get(BASE + "?" + urllib.parse.urlencode(q))
        works = d.get("works", [])
        page = d.get("page", {})
        total = page.get("total", total)
        for w in works:
            fh.write(json.dumps(w, ensure_ascii=False) + "\n")
        n += len(works)
        pages += 1
        if pages % 10 == 0:
            print(f"  {n}/{total} after {pages} pages", flush=True)
        if not page.get("has_more") or not page.get("next_cursor") or not works:
            break
        cursor = page["next_cursor"]
        time.sleep(0.25)
print(f"done: {n} works in {pages} pages (API total {total}) -> {OUT}")
