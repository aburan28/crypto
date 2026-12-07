#!/usr/bin/env python3
"""Embedding degree k = ord(p mod n) of each NIST prime curve (Frobenius eigenvalue p on E[n]).

n-1 factor hints come from the FactorDB responses saved in outputs/factordb/<curve>_n_minus_1.json;
they are re-multiplied and every prime factor gets a PARI ECPP certificate. When n-1 is not
completely factored (P-521), the order is determined exactly at every known prime and the
remaining part is bounded below by trial division of the composite cofactor.
Output: outputs/embedding.json, certificates in outputs/certs/<curve>-n-minus-1.json."""
import json, math, sys
from pathlib import Path
import cypari2

pari = cypari2.Pari()
pari.allocatemem(2 * 10**9, silent=True)
sys.path.insert(0, str(Path(__file__).resolve().parent))
from cm_structure import certify  # noqa: E402  (same certificate format)

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
TRIAL = 2**30


def main():
    P = json.load(open(OUT / "params.json"))
    global HINTS
    HINTS = json.load(open(OUT / "factor_hints.json"))
    res = {}
    for name, r in P.items():
        p, n = int(r["p"]), int(r["n"])
        fdb = json.load(open(OUT / "factordb" / f"{name}_n_minus_1.json"))
        fac = [(int(q), int(e)) for q, e in fdb["factors"]]
        split = HINTS.get(name, {}).get("n_minus_1_split")
        if split:   # composite FactorDB cofactor split here (ECM); hint re-checked below
            C = int(split["composite"])
            parts = [int(x) for x in split["factors"]]
            assert math.prod(parts) == C and (C, 1) in fac
            fac = [f for f in fac if f != (C, 1)] + [(q, 1) for q in parts]
        assert math.prod(q**e for q, e in fac) == n - 1
        certs, primes, composite = {}, [], []
        for q, e in fac:
            if pari.ispseudoprime(q):
                c = certify(q)
                assert c["valid"]
                certs[str(q)] = c
                primes.append((q, e))
            else:
                composite.append((q, e))
        (OUT / "certs" / f"{name}-n-minus-1.json").write_text(json.dumps(certs, indent=0) + "\n")
        m = n - 1
        val = {}
        for q, e in primes:
            x = pow(p, m // q**e, n)
            v = 0
            while x != 1:
                x = pow(x, q, n)
                v += 1
            val[str(q)] = {"exponent_in_n_minus_1": e, "exponent_in_k": v}
        known_part = math.prod(q ** v["exponent_in_k"] for q, v in ((int(a), b) for a, b in val.items()))
        entry = {"factordb_id": fdb["id"], "factordb_status": fdb["status"],
                 "split_here": split["source"] if split else None,
                 "n_minus_1_factors": [[str(q), e] for q, e in fac],
                 "composite_cofactors": [str(q) for q, _ in composite], "valuations": val}
        if not composite:
            fa = pari("[" + ";".join(f"{q},{e}" for q, e in primes) + "]")   # certified factorization of n-1
            k = int(pari.znorder(pari.Mod(p, n), [m, fa]))
            assert k == known_part and pow(p, k, n) == 1
            entry.update(k=str(k), k_bits=k.bit_length(), n_minus_1_over_k=str(m // k), exact=True)
        else:
            assert len(composite) == 1 and composite[0][1] == 1
            C = composite[0][0]
            y = pow(p, m // C, n)
            Fc = pari.factor(C, TRIAL)
            small = [int(Fc[0][i]) for i in range(len(Fc[0]) - 1)]
            assert not small, "composite cofactor has a factor below the trial bound"
            entry.update(exact=False, C_digits=len(str(C)), C_part_of_k_nontrivial=(y != 1),
                         trial_division_bound=TRIAL, known_part_of_k=str(known_part),
                         k_lower_bound=f"k = {known_part} * k_C with k_C | C, k_C > 1, and every prime factor of C exceeds 2^30",
                         log2_k_lower_bound=math.log2(known_part) + 30)
        res[name] = entry
        print(name, {k_: v for k_, v in entry.items() if k_ in ("k_bits", "n_minus_1_over_k", "exact", "C_part_of_k_nontrivial", "log2_k_lower_bound")}, flush=True)
    (OUT / "embedding.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
