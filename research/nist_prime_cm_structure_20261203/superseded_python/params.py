#!/usr/bin/env python3
"""Load and cross-check the five NIST prime-field curve parameter sets.

Sources (two independent ones, compared field by field):
  A. docs/curves/standards/parameters.json (pinned CRoCS std-curves records, nist/P-*)
  B. OpenSSL `ecparam -param_enc explicit -text` (library tables, X9.62 seed included)
Checks: identical p, a, b, Gx, Gy, n, h, seed; a = -3 mod p; G on curve; the
X9.62 / FIPS 186 seed relation b^2 * c = -27 (mod p).
Primality, n*G = O and the Hasse argument are done in PARI (cm_structure.py).
"""
import hashlib, json, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]  # crypto checkout root
CURVES = [("P-192", "prime192v1"), ("P-224", "secp224r1"), ("P-256", "prime256v1"),
          ("P-384", "secp384r1"), ("P-521", "secp521r1")]


def from_registry():
    d = json.load(open(ROOT / "docs/curves/standards/parameters.json"))
    out = {}
    for c in d["curves"]:
        sid = c["source_id"]
        if sid.startswith("nist/P-"):
            name = sid.split("/")[1]
            out[name] = dict(
                p=int(c["field"]["p"], 16), a=int(c["params"]["a"]["raw"], 16),
                b=int(c["params"]["b"]["raw"], 16), gx=int(c["generator"]["x"]["raw"], 16),
                gy=int(c["generator"]["y"]["raw"], 16), n=int(c["order"], 16),
                h=int(c["cofactor"], 16), seed=c["characteristics"]["seed"].lower())
    return out


def _hexblock(text, label):
    m = re.search(label + r":\s*\n((?:\s+[0-9a-f:]+\n)+)", text)
    return int(re.sub(r"[\s:]", "", m.group(1)), 16)


def from_openssl(name):
    txt = subprocess.run(["openssl", "ecparam", "-name", name, "-param_enc", "explicit",
                          "-text", "-noout"], capture_output=True, text=True, check=True).stdout
    g = _hexblock(txt, "Generator \\(uncompressed\\)")
    blen = (g.bit_length() + 7) // 8
    gb = g.to_bytes(blen, "big")
    assert gb[0] == 4
    half = (len(gb) - 1) // 2
    seed_m = re.search(r"Seed:\s*\n((?:\s+[0-9a-f:]+\n)+)", txt)
    cof = re.search(r"Cofactor:\s*(\d+)", txt)
    return dict(p=_hexblock(txt, "Prime"), a=_hexblock(txt, "A"), b=_hexblock(txt, "B"),
                gx=int.from_bytes(gb[1:1 + half], "big"), gy=int.from_bytes(gb[1 + half:], "big"),
                n=_hexblock(txt, "Order"), h=int(cof.group(1)),
                seed=re.sub(r"[\s:]", "", seed_m.group(1)), openssl_version=subprocess.run(
                    ["openssl", "version"], capture_output=True, text=True).stdout.strip())


def x962_c_from_seed(seed_hex, p):
    """ANSI X9.62 (1998) A.3.3.1 / FIPS 186-4 D.6 c from a 160-bit seed."""
    S = bytes.fromhex(seed_hex)
    g = len(S) * 8
    t = p.bit_length()
    s, h = (t - 1) // 160, t - 160 * ((t - 1) // 160)
    H = hashlib.sha1(S).digest()
    c0 = int.from_bytes(H, "big") & ((1 << h) - 1)
    W = c0 & ~(1 << (h - 1))  # leftmost of the h bits set to 0
    z = int.from_bytes(S, "big")
    for i in range(1, s + 1):
        si = ((z + i) % (1 << g)).to_bytes(g // 8, "big")
        W = (W << 160) | int.from_bytes(hashlib.sha1(si).digest(), "big")
    return W


def main():
    reg = from_registry()
    out = {}
    for name, osl in CURVES:
        A, B = reg[name], from_openssl(osl)
        diff = [k for k in ("p", "a", "b", "gx", "gy", "n", "h", "seed") if A[k] != B[k]]
        p, a, b = A["p"], A["a"], A["b"]
        c = x962_c_from_seed(A["seed"], p)
        rec = dict(name=name, openssl_name=osl, sources_agree=not diff, differing_fields=diff,
                   a_is_minus3=(a == p - 3),
                   G_on_curve=(A["gy"] ** 2 - (A["gx"] ** 3 + a * A["gx"] + b)) % p == 0,
                   seed_c=str(c), seed_relation_b2c_eq_minus27=(b * b * c) % p == (-27) % p,
                   seed_c_nonzero=(c % p != 0), seed_4c_plus_27_nonzero=((4 * c + 27) % p != 0),
                   **{k: (str(v) if isinstance(v, int) else v) for k, v in A.items()},
                   openssl_version=B["openssl_version"])
        out[name] = rec
        ok = rec["sources_agree"] and rec["a_is_minus3"] and rec["G_on_curve"] and rec["seed_relation_b2c_eq_minus27"]
        print(f"{name}: sources_agree={rec['sources_agree']} a=-3:{rec['a_is_minus3']} "
              f"G_on_E:{rec['G_on_curve']} seed b^2c=-27:{rec['seed_relation_b2c_eq_minus27']} -> {'OK' if ok else 'FAIL'}")
        if not ok:
            sys.exit(1)
    dest = Path(__file__).resolve().parents[1] / "outputs/params.json"
    dest.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", dest)


if __name__ == "__main__":
    main()
