#!/usr/bin/env python3
"""Resumable, checkpointing driver for the nine stage-(a) sphere sums.

Replaces run_sphere.py, which computed all nine sums in one pass and wrote
its results only at the very end -- so a reboot or an OOM lost everything
(the original run reached 21,427 s on sum (6,0) with nothing on disk).

This driver:
  * reads sphere_checkpoint.json and skips every sum already recorded;
  * writes the checkpoint back after EVERY completed sum, atomically
    (write temp -> flush -> fsync -> os.replace -> fsync parent dir);
  * installs SIGTERM/SIGINT handlers that stop before starting the next
    sum and never write a completion marker, so `exp stop` / shutdown
    leaves a valid partial checkpoint and `exp resume` continues;
  * only writes sphere_results.json once all nine sums are present.

Idempotent: re-running it after any interruption recomputes only what is
still missing. Every number stays [pcc:unverified].
"""
import json
import os
import signal
import sys
import time

from family import Family
from f47direct import Curve, WeightOracle, build_chain
from s5core import pdeg

HERE = os.path.dirname(os.path.abspath(__file__))
CKPT = os.path.join(HERE, "sphere_checkpoint.json")
FINAL = os.path.join(HERE, "sphere_results.json")

_stop = False


def _request_stop(signum, frame):
    # Do not write anything here: the checkpoint on disk is already valid.
    global _stop
    _stop = True
    sys.stderr.write("\n[signal %d] finishing current sum, then stopping; "
                     "no completion marker will be written\n" % signum)
    sys.stderr.flush()


signal.signal(signal.SIGTERM, _request_stop)
signal.signal(signal.SIGINT, _request_stop)


def atomic_write_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=1)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)
    dfd = os.open(os.path.dirname(path), os.O_RDONLY)
    try:
        os.fsync(dfd)
    finally:
        os.close(dfd)


def load_ckpt():
    with open(CKPT) as fh:
        return json.load(fh)


GRID = [(C, J) for C in (0, 3, 6) for J in (0, 1, 2)]

def main():
    ck = load_ckpt()
    sums = ck.setdefault("sums", {})

    p = 47
    fam = Family(p, (0, 0, 0, 1, 8), [(0, 14), (25, 17)], (2, 3))
    c47 = Curve(p, [0, 0, 0, 1, 8])
    P, Q = (0, 14), (25, 17)
    chain = build_chain(49, 3, 1)
    orc = WeightOracle(c47, [P, Q], chain, 2)

    for (C, J) in GRID:
        key = "%d_%d" % (C, J)
        if key in sums:
            print("skip  C=%d J=%d (already in checkpoint, %s)"
                  % (C, J, sums[key].get("provenance", "?")), flush=True)
            continue
        if _stop:
            print("stopping before C=%d J=%d on signal" % (C, J), flush=True)
            break

        t0 = time.time()
        s_dir = orc.sphere_sum(C, 1, J, 3)
        s_fam = fam.sphere_sum(C, 1, J, 3, chain)
        n, m = s_fam
        degs = [pdeg(x) for x in n]
        val1 = fam.at_one(s_fam)
        el = time.time() - t0

        sums[key] = {
            "direct": s_dir, "family_at_1": val1, "m": m,
            "deg_N": degs, "match": val1 == s_dir,
            "elapsed_s": round(el, 1), "provenance": "resumable-run",
        }
        ck["pending"] = [k for k in ck.get("pending", []) if k != key]
        atomic_write_json(CKPT, ck)
        print("C=%d J=%d direct=%d family=%d m=%d degN=%s match=%s (%.0fs) "
              "[checkpointed]"
              % (C, J, s_dir, val1, m, degs, val1 == s_dir, el), flush=True)

    missing = [("%d_%d" % (C, J)) for (C, J) in GRID
               if "%d_%d" % (C, J) not in sums]
    if missing:
        print("incomplete: %d/9 sums done, missing %s"
              % (9 - len(missing), missing), flush=True)
        return 1

    mismatched = sorted(k for k, v in sums.items() if not v.get("match"))
    atomic_write_json(FINAL, {k: sums[k] for k in sorted(sums)})
    print("all 9 sums present; mismatches: %s" % (mismatched or "none"),
          flush=True)
    print("wrote %s" % FINAL, flush=True)
    return 0 if not mismatched else 2


if __name__ == "__main__":
    sys.exit(main())
