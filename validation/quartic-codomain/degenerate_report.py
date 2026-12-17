#!/usr/bin/env python3
"""Verbatim record of what the unchanged builder does on the census kernels labelled "degenerate" (val = 0).

Usage: python3 -I degenerate_report.py OUTDIR CENSUS_JSONL DEGENERATE_MANIFEST OUT_TXT

Reads OUTDIR/degenerate/k{NN}/{stdout.txt, stderr.txt, exit_code.txt, run_p*.jsonl}, one process per kernel
(degenerate_arm.sh). Prints one table and a verbatim appendix (exit code, stdout, stderr of every process). When a
build succeeded it also recounts N1 and N2 of the printed quartic with the independent Python counter of check.py
and classifies P_X against P_J and P_J(-T). It does not pass or fail any kernel and does not interpret a result as
a label error: a "degenerate" census label (val = 0) makes no prediction about P_X. Every key is read with [].
"""
import glob
import json
import os
import sys

outdir, cenp, manp, outp = sys.argv[1:5]
# independent counter functions from check.py (the file's top level up to main(); no Rust code involved)
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "check.py")).read().split("def main():")[0]
ns = {"__name__": "check_funcs"}
exec(compile(src, "check.py", "exec"), ns)
charpoly, twist, n1q, n2q = ns["charpoly"], ns["twist"], ns["n1_quartic"], ns["n2_quartic"]

census = [json.loads(l) for l in open(cenp)]
ckey = {(r["p"], r["curve"]): r for r in census}
man = json.load(open(manp))["kernels"]
assert len(man) == 27
LINES = []


def say(s=""):
    LINES.append(s)
    print(s)


tally = {"exit0": 0, "exit_nonzero": 0, "row_status_ok": 0, "row_status_other": 0, "no_row": 0}
verb = []
say("| # | p | curve | L | census val | exit code | builder status | informative (P_J != P_J(-T)) | P_X equals | N1,N2 recount by checker |")
say("|--:|--:|--:|--:|--:|--:|:--|:--|:--|:--|")
for i, k in enumerate(man):
    d = os.path.join(outdir, "degenerate", "k%02d" % i)
    code = open(os.path.join(d, "exit_code.txt")).read().strip()
    so = open(os.path.join(d, "stdout.txt")).read()
    se = open(os.path.join(d, "stderr.txt")).read()
    verb.append((i, k, code, so, se))
    p, curve, L = k["p"], k["curve"], k["L"]
    c = ckey[(p, curve)]
    val = [kk["val"] for kk in c["kernels"] if kk["L"] == L][0]
    assert val == 0 and [kk["label"] for kk in c["kernels"] if kk["L"] == L][0] == "degenerate"
    tally["exit0" if code == "0" else "exit_nonzero"] += 1
    rows = []
    for fp in glob.glob(os.path.join(d, "run_p*.jsonl")):
        rows += [json.loads(x) for x in open(fp).read().splitlines()]
    if not rows:
        tally["no_row"] += 1
        say(f"| {i} | {p} | {curve} | {L} | {val} | {code} | no row written | | | |")
        continue
    assert len(rows) == 1
    r = rows[0]
    assert (r["p"], r["curve"], r["L"]) == (p, curve, L) and r["label"] == "degenerate"
    st = r["status"]
    tally["row_status_ok" if st == "ok" else "row_status_other"] += 1
    if st != "ok":
        say(f"| {i} | {p} | {curve} | {L} | {val} | {code} | {st} | | | |")
        continue
    PJ = charpoly(p, c["N"])
    tw = twist(PJ)
    NX = r["NX"]
    PX = charpoly(p, NX)
    cls = "both" if (PX == PJ and PX == tw) else "P_J" if PX == PJ else "P_J(-T)" if PX == tw else "neither"
    n1 = n1q(r["G"], p)
    n2 = n2q(r["G"], p)
    say(f"| {i} | {p} | {curve} | {L} | {val} | {code} | ok (nsign {r['nsign']}, nstab {r['nstab']}) | {PJ != tw} | {cls} | N1 {n1 == NX[0]}, N2 {n2 == NX[1]} |")
say("")
say(f"totals over the 27 kernels: process exit code 0 on {tally['exit0']}, non-zero on {tally['exit_nonzero']}; run row with status ok {tally['row_status_ok']}, row with another status {tally['row_status_other']}, no row {tally['no_row']}")
say("")
say("## verbatim process output (exit code, stdout, stderr), one block per kernel")
for i, k, code, so, se in verb:
    say(f"### kernel {i}: p={k['p']} curve={k['curve']} L={k['L']}  exit code {code}")
    say("stdout:")
    say(so.rstrip("\n") if so.strip() else "(empty)")
    say("stderr:")
    say(se.rstrip("\n") if se.strip() else "(empty)")
    for fp in sorted(glob.glob(os.path.join(outdir, "degenerate", "k%02d" % i, "run_p*.jsonl"))):
        say("row: " + open(fp).read().strip())
open(outp, "w").write("\n".join(LINES) + "\n")
