"""Command line: python3 -m ecdlp_estimators (run from tools/ecdlp-estimators)."""

import argparse
import json
import math

from .ecdlp import ECDLPEstimator, ECDLPProblem, ksum_oracle, polylog_oracle


def main(argv=None):
    ap = argparse.ArgumentParser(description="ECDLP hardness estimate (unverified desk model)")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--prime-bits", type=float, help="log2 r for a prime-field curve (r ~ p)")
    g.add_argument("--binary", type=int, metavar="N", help="binary field F_2^N (r ~ 2^(N-1))")
    ap.add_argument("--log2-r", type=float, help="override log2 r")
    ap.add_argument("--koblitz", action="store_true", help="Frobenius automorphisms for rho (|Aut| = 2N)")
    ap.add_argument("--oracle", choices=["ksum", "polylog"], default="ksum")
    ap.add_argument("--dreg", default="semi_regular", help="'semi_regular' or a fixed integer degree")
    ap.add_argument("--memory-access", type=int, default=0, choices=[0, 1, 2, 3])
    ap.add_argument("--memory-bound", type=float, default=math.inf, help="log2 points")
    ap.add_argument("--native-gae", type=float, default=0.1)
    ap.add_argument("--bits", action="store_true", help="report bit operations instead of GAE")
    ap.add_argument("--band", action="store_true", help="print the section 5a band (0, 0.1, 1 GAE)")
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)

    if a.prime_bits is not None:
        prob = ECDLPProblem(a.log2_r or a.prime_bits, a.prime_bits, char="p", memory_bound=a.memory_bound)
    else:
        aut = 2 * a.binary if a.koblitz else 2
        prob = ECDLPProblem(a.log2_r or a.binary - 1, a.binary, char=2, n=a.binary,
                            automorphisms=aut, memory_bound=a.memory_bound)
    kw = {"oracle": polylog_oracle if a.oracle == "polylog" else ksum_oracle,
          "dreg": int(a.dreg) if a.dreg.isdigit() else a.dreg}
    est = ECDLPEstimator(prob, memory_access=a.memory_access, native_gae=a.native_gae, **kw)
    if a.json:
        out = {name: (None if r is None else {"log2_gae": r.time, "log2_gae_ram": r.time_ram,
                                              "log2_S": est.s_metric(r), "log2_memory": r.memory,
                                              "parameters": r.parameters, "phases": r.phases})
               for name, r in est.estimate().items()}
        out["_problem"] = repr(prob)
        out["_status"] = "unverified desk estimate"
        print(json.dumps(out, indent=2, default=str))
    else:
        print(prob)
        print(est.table(bits=a.bits))
    if a.band:
        band = est.band()
        names = [x.name for x in est.algs]
        print("\nsection 5a band, log2 GAE at native price 0 / 0.1 / 1:")
        for n in names:
            print(f"  {n:24s} " + "  ".join(f"{band[p][n]:7.2f}" for p in band))
        if "pollard_rho" in names:
            for n in names:
                if n != "pollard_rho":
                    o = est.stable_order(band, n, "pollard_rho")
                    print(f"  {n} vs rho: " + (f"'{o}' across the band" if o else "order not stable: unranked"))


if __name__ == "__main__":
    main()
