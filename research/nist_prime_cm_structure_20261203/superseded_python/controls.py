#!/usr/bin/env python3
"""Controls for the End(E) and certificate checks.

1. Negative/positive control on the real P-224 isogeny class: the 3-isogeny volcano at
   P-224 has height 1 (f_pi = 3). Its crater curves have End = O_K, its floor curves
   End = Z[pi] (conductor 3). Every detector used for P-224 is re-run on (a) the
   crater neighbour and (b) each of the three floor children, with models of the same
   trace t (n * R = O for random R). The detectors must answer 'crater' for (a) and
   'floor' for (b):
     - roots of Phi_3(j, X) in F_p            (crater 4, floor 1)
     - roots of the 3-division polynomial      (crater 4, floor 1)
     - E^t(F_p) structure, Lenstra prediction  (crater Z/3 x Z/(N/3), floor cyclic)
     - E(F_{p^2}) structure, Lenstra prediction (gcd computed for the hypothesised order)
2. Tamper tests for verify_independent.py: corrupted certificates and a strong
   pseudoprime must be rejected.
Output: outputs/controls.json."""
import copy, json, math, sys
from pathlib import Path
import cypari2

pari = cypari2.Pari()
pari.allocatemem(2 * 10**9, silent=True)
HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
sys.path.insert(0, str(HERE / "scripts"))
import verify_independent as vi  # noqa: E402
SEED = 20261203


def struct_g_ok(E, N, g, primes, trials=16):
    e = N // g
    pari.setrand(SEED)
    pts = [pari.random(E) for _ in range(trials)]
    killed = all(pari.ellmul(E, R, e) == pari("[0]") for R in pts)
    exact = all(any(pari.ellmul(E, R, e // q) != pari("[0]") for R in pts) for q in primes if e % q == 0)
    return killed and exact


def model_with_trace(j, p, n, t):
    k = j * pow(1728 - j, -1, p) % p
    A, B = 3 * k % p, 2 * k % p
    E = pari.ellinit([A, B], p)
    pari.setrand(SEED)
    if all(pari.ellmul(E, pari.random(E), n) == pari("[0]") for _ in range(4)):
        return E, (A, B)
    d = 2
    while pari.kronecker(d, p) != -1:
        d += 1
    A, B = A * d * d % p, B * d**3 % p
    E = pari.ellinit([A, B], p)
    assert all(pari.ellmul(E, pari.random(E), n) == pari("[0]") for _ in range(4))
    return E, (A, B)


def detectors(E, AB, p, n, t, tw, tw_primes, n2_primes):
    A, B = AB
    j = (1728 * 4 * A**3 * pow(4 * A**3 + 27 * B * B, -1, p)) % p
    phi_roots = len(pari.polrootsmod(pari.polmodular(3, 0, pari.Mod(j, p))))
    psi_roots = len(pari.polrootsmod(pari.elldivpol(E, 3) * pari.Mod(1, p)))
    # Lenstra predictions under the two hypotheses (x0 = (t-3)/2: pi = x0 + 3w in O_K)
    x0 = (t - 3) // 2
    g_tw = {"O_K": math.gcd(x0 + 1, 3), "Z[pi]": math.gcd(0 + 1, 1)}
    g_p2 = {"O_K": math.gcd(t * x0 - p - 1, 3 * t), "Z[pi]": math.gcd(p + 1, t)}
    d = 2
    while pari.kronecker(d, p) != -1:
        d += 1
    Et = pari.ellinit([A * d * d % p, B * d**3 % p], p)
    tw_obs = {h: struct_g_ok(Et, tw, g, tw_primes) for h, g in g_tw.items()}
    E2 = pari.ellinit([A, B], pari.ffgen([p, 2]))
    p2_obs = {h: struct_g_ok(E2, n * tw, g, n2_primes) for h, g in g_p2.items()}
    return {"j": str(j), "phi3_roots": phi_roots, "psi3_roots": psi_roots,
            "twist_g_pred": {h: g for h, g in g_tw.items()}, "twist_structure_matches": tw_obs,
            "Fp2_g_pred": g_p2, "Fp2_structure_matches": p2_obs,
            "verdict": ("crater" if phi_roots == 4 and psi_roots == 4 and tw_obs["O_K"] and p2_obs["O_K"]
                        and not tw_obs["Z[pi]"] else
                        "floor" if phi_roots == 1 and psi_roots == 1 and tw_obs["Z[pi]"] and p2_obs["Z[pi]"]
                        and not tw_obs["O_K"] else "inconsistent")}


def volcano_control():
    P = json.load(open(OUT / "params.json"))["P-224"]
    H = json.load(open(OUT / "factor_hints.json"))["P-224"]
    p, a, b, n = int(P["p"]), int(P["a"]), int(P["b"]), int(P["n"])
    t = p + 1 - n
    tw = p + 1 + t
    tw_primes = [int(q) for q, _ in H["twist"]["factors"]]
    n2_primes = [n] + tw_primes
    j0 = (1728 * 4 * a**3 * pow(4 * a**3 + 27 * b * b, -1, p)) % p
    roots = [int(pari.lift(r)) for r in pari.polrootsmod(pari.polmodular(3, 0, pari.Mod(j0, p)))]
    out = {"P-224": detectors(pari.ellinit([a, b], p), (a, b), p, n, t, tw, tw_primes, n2_primes), "neighbours": []}
    for r in roots:
        E, AB = model_with_trace(r, p, n, t)
        dct = detectors(E, AB, p, n, t, tw, tw_primes, n2_primes)
        out["neighbours"].append(dct)
    verdicts = sorted(d["verdict"] for d in out["neighbours"])
    out["expected"] = {"P-224": "crater", "neighbours": ["crater", "floor", "floor", "floor"]}
    out["passed"] = out["P-224"]["verdict"] == "crater" and verdicts == ["crater", "floor", "floor", "floor"]
    return out


def tamper_tests():
    certs = json.load(open(OUT / "certs" / "P-521.json"))
    big = max(certs.values(), key=lambda c: len(c.get("steps", [])))
    results = {}

    def rejects(cert):
        try:
            vi.check_ecpp(cert)
            return False
        except vi.Fail:
            return True
    results["untouched_accepted"] = not rejects(big)
    for field, idx in (("t", 1), ("s", 2), ("a4", 3)):
        c = copy.deepcopy(big)
        c["steps"][3][idx] = str(int(c["steps"][3][idx]) + 2)
        results[f"corrupt_{field}_rejected"] = rejects(c)
    c = copy.deepcopy(big)
    c["steps"][5][4][0] = str(int(c["steps"][5][4][0]) + 1)
    results["corrupt_point_rejected"] = rejects(c)
    c = copy.deepcopy(big)
    del c["steps"][2]
    results["broken_chain_rejected"] = rejects(c)
    results["strong_pseudoprime_3215031751_rejected_by_MR"] = not vi.mr_prime(3215031751)
    results["psp_3825123056546413051_rejected_by_MR"] = not vi.mr_prime(3825123056546413051)
    results["passed"] = all(results.values())
    return results


def main():
    res = {"volcano_control_P224": volcano_control(), "verifier_tamper_tests": tamper_tests(), "seed": SEED,
           "pari": str(pari.version())}
    (OUT / "controls.json").write_text(json.dumps(res, indent=1) + "\n")
    v = res["volcano_control_P224"]
    print("P-224:", v["P-224"]["verdict"], "neighbours:", [d["verdict"] for d in v["neighbours"]],
          "passed:", v["passed"])
    print("tamper:", res["verifier_tamper_tests"])
    if not (v["passed"] and res["verifier_tamper_tests"]["passed"]):
        sys.exit(1)


if __name__ == "__main__":
    main()
