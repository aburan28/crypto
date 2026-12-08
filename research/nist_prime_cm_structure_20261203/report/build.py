"""Layout only: fills the tables of REPORT.src.md from outputs/*.json and logs/*.jsonl and writes
REPORT.md, then report/report.typ (pandoc) and report/REPORT.pdf (typst). No number is computed
here beyond formatting (bit lengths, digit counts) of values read from the JSON files.

    <venv with typst>/bin/python -I report/build.py   (from the study directory)
"""
import collections
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CURVES = ["P-192", "P-224", "P-256", "P-384", "P-521"]
SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def load(p):
    with open(os.path.join(HERE, p)) as f:
        return json.load(f)


CM, PAR, EMB = load("outputs/cm_structure.json"), load("outputs/params.json"), load("outputs/embedding.json")
VER, CTRL, VOL = load("outputs/independent_verification.json"), load("outputs/controls.json"), load("outputs/p224_volcano3.json")


def classgroups():
    res = {}
    for c in CURVES:
        for path, src in ((f"logs/native_classgroup_{c}.jsonl", "native driver, PARI 2.19.1"),
                          (f"logs/gp_classgroup_{c}.jsonl", "gp 2.15.4"),
                          (f"superseded_python/logs/classgroup_{c}.jsonl", "cypari2, PARI 2.19.1 (first pass)")):
            p = os.path.join(HERE, path)
            if c not in res and os.path.exists(p) and os.path.getsize(p) > 0:
                with open(p) as f:
                    r = json.loads(f.readline())
                r["source"], r["path"] = src, path
                res[c] = r
    return res


CG = classgroups()


def b(x):
    return f"{math.log2(abs(int(x))):.2f}"


def nb(x):
    return int(abs(int(x))).bit_length()


def prime_tok(q, e=1):
    s = str(q) if len(str(q)) <= 12 else f"p{len(str(q))}"
    return s + (str(e).translate(SUP) if e > 1 else "")


def fact(F):
    return " · ".join(prime_tok(q, e) for q, e in F)


def pattern(v):
    if v is None:
        return "–"
    c = collections.Counter(v)
    return " ".join(f"{d}" + (str(m).translate(SUP) if m > 1 else "") for d, m in sorted(c.items()))


def row(cells):
    return "| " + " | ".join(str(x).replace("|", "\\|") for x in cells) + " |"


def table(head, rows, align=None):
    out = [row(head), "|" + "|".join(align or [":--"] * len(head)) + "|"]
    out += [row(r) for r in rows]
    return "\n".join(out)


def t_params():
    rows = []
    for c in CURVES:
        d, P = CM[c], PAR[c]
        rows.append([c, P["openssl_name"], nb(d["p"]), f"`{d['t']}`", d["t_bits"], f"{d['hasse_ratio']:.4f}",
                     d["p_mod_3_4_8"][2], d["t_mod_2_3_4_8_9"][3],
                     "yes" if P["sources_agree"] and P["G_on_curve"] and P["seed_relation_b2c_eq_minus27"] else "NO"])
    return table(["curve", "OpenSSL", "log₂p bits", "trace t = p + 1 − n", "bits t", "t/(2√p)", "p mod 8", "t mod 8",
                  "params ✓"], rows)


def t_frob():
    rows = []
    for c in CURVES:
        d = CM[c]
        rows.append([c, d["Dpi_bits"], fact(d["Dpi_factorization"]), d["f_pi"], d["D_K_bits"], d["D_K_mod_8"],
                     d["omega_D_K"], f"{d['log2_absDK_minus_log2_p']:+.3f}"])
    return table(["curve", "bits |t²−4p|", "t² − 4p = −(…) (pN = N-digit prime, all ECPP-certified)", "f_π",
                  "bits |D_K|", "D_K mod 8", "ω(D_K)", "log₂|D_K| − log₂p"], rows)


def t_dk():
    return "\n".join(f"- **{c}**: D_K = `{CM[c]['D_K']}`" for c in CURVES)


def t_end():
    rows = []
    for c in CURVES:
        d = CM[c]
        vol = d["volcano_at_conductor_primes"]
        lvl = "; ".join(f"ℓ = {v['l']}: Φ_ℓ roots {v['phi_roots_in_Fp']}, ψ_ℓ roots {v['psi_roots_in_Fp']} → {v['level']}"
                        for v in vol) or "– (f_π = 1: End = Z[π] = O_K forced)"
        rows.append([c, "O_K" if d["End"] == "O_K" else d["End"], d["index_End_over_Zpi"], lvl,
                     d["class_number"]["isogeny_class_size_over_h_OK"], d["min_norm_bits"],
                     f"{d['log2_min_norm_minus_log2_p']:+.3f}"])
    return table(["curve", "End(E)", "[End : Z[π]]", "level evidence", "#isogeny class / h(O_K)",
                  "bits min non-scalar norm (1+|D|)/4", "log₂(norm) − log₂p"], rows)


def t_genus():
    rows = []
    for c in CURVES:
        g, k = CM[c]["genus"], CM[c]["class_number"]
        e = k["euler_product"][-1]
        gr = k["grh_LLS2015"]
        rows.append([c, len(g["prime_discriminants"]), g["two_rank"], g["four_rank_redei"], g["h_divisible_by"],
                     f"{e['L1']:.4f}", f"{e['log2_h_est']:.2f}", f"[{gr['log2_h_lower']:.2f}, {gr['log2_h_upper']:.2f}]",
                     f"{k['log2_sqrt_absD_over_pi']:.2f}"])
    return table(["curve", "prime discs", "2-rank Cl", "4-rank (Rédei)", "2-power ⎮ h", "L(1,χ) (p ≤ 10⁷)",
                  "log₂ h (estimate)", "log₂ h GRH interval (LLS 2015)", "log₂(√|D|/π)"], rows)


def cl_str(cyc):
    """Z/c1 × (Z/c2)^k ...: runs of equal invariant factors written as powers."""
    sup = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
    parts, i = [], 0
    while i < len(cyc):
        j = i
        while j < len(cyc) and cyc[j] == cyc[i]:
            j += 1
        parts.append(f"Z/{cyc[i]}" if j - i == 1 else f"(Z/{cyc[i]}){str(j - i).translate(sup)}")
        i = j
    return " × ".join(parts)


def t_exact_h():
    rows = []
    for c in CURVES:
        if c in CG:
            r = CG[c]
            rows.append([c, f"`{r['h']}`", b(r["h"]), cl_str(r["cyc"]),
                         r["seconds"], r["source"]])
        else:
            rows.append([c, "not computed", "–", "–", "–",
                         "native run not finished when this report was built" if c in ("P-224", "P-256") else
                         f"out of reach here (subexponential, |D_K| ≈ 2^{len(bin(abs(int(CM[c]['D_K'])))) - 2})"])
    return table(["curve", "h(O_K) (GRH)", "log₂ h", "Cl(O_K)", "seconds", "source"], rows)


CG_SOURCES = (("logs/native_classgroup_{}.jsonl", "native/classgroup.c, PARI 2.19.1"),
              ("logs/gp_classgroup_{}.jsonl", "gp 2.15.4"),
              ("superseded_python/logs/classgroup_{}.jsonl", "cypari2, PARI 2.19.1 (first pass)"))


def t_cg_check():
    """Driver control and agreement between independent class-group runs (every finished source, per curve)."""
    k = load("outputs/classgroup_control.json")
    out = [f"Result: {k['cases']} cases; h agrees with `qfbclassno` in {k['h_agree_qfbclassno']}, the structure "
           f"agrees with gp 2.15.4's `quadclassunit` in {k['structure_agree_gp_quadclassunit']}; mismatches: "
           f"{len(k['mismatches'])}; passed: {'yes' if k['passed'] else 'NO'} (`outputs/classgroup_control.json`)."]
    for c in CURVES:
        runs = []
        for path, name in CG_SOURCES:
            q = os.path.join(HERE, path.format(c))
            if os.path.exists(q) and os.path.getsize(q) > 0:
                r = json.loads(open(q).readline())
                runs.append((name, int(r["h"]), [int(x) for x in r["cyc"]]))
        if len(runs) > 1:
            same = all(h == runs[0][1] and cy == runs[0][2] for _, h, cy in runs)
            out.append(f"{c}: {len(runs)} runs ({'; '.join(n for n, _, _ in runs)}) give "
                       f"{'the same h and the same group' if same else 'DIFFERENT results'}.")
    gp192 = os.path.join(HERE, "logs/gp_classgroup_P-192.jsonl")
    if not (os.path.exists(gp192) and os.path.getsize(gp192) > 0):
        out.append("P-192 under gp 2.15.4 (the cross-version run): not completed. It needs about 3.5 h. The first "
                   "attempt computed the group but lost it to a syntax error in its final `print` "
                   "(`logs/gp_classgroup_P-192.attempt1.err`, since fixed). The next three were stopped by restarts "
                   "of this session's host, and it was not launched again here. The class groups therefore rest on "
                   "one PARI version (2.19.1) at full size; the 200-case control above compares the two versions "
                   "on small D.")
    return "\n\n".join(out)


def t_two_sylow():
    """2-Sylow subgroup of Cl(O_K) without GRH (outputs/two_sylow.json), re-checked by nistcm verify."""
    path = os.path.join(HERE, "outputs/two_sylow.json")
    if not os.path.exists(path):
        return "(no 2-Sylow file)"
    t2 = load("outputs/two_sylow.json")
    vv = VER.get("two_sylow", {})
    sup = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
    rows = []
    for c in t2["curves"]:
        ex = sorted((g["order"] for g in c["generators"]), reverse=True)
        cnt = collections.Counter(ex)
        grp = " × ".join(f"Z/{o}" if m == 1 else f"(Z/{o}){str(m).translate(sup)}" for o, m in sorted(cnt.items(), reverse=True))
        ranks = ", ".join(f"{2 ** (k + 1)}: {d}" for k, d in enumerate(c["ranks_2k"]))
        ok = vv.get(c["curve"], {})
        rows.append([c["curve"], len(c["D_K_primes"]), grp, ranks, c["v2_h"], f"2^{c['v2_h']} = {2 ** c['v2_h']}",
                     "✓" if ok and "FAILED" not in ok else "✗"])
    k = t2["control"]
    head = (f"Control: {k['cases']} random odd fundamental D (seed {k['seed']}), {k['cases_with_factor_of_order_ge_8']} of them "
            f"with a cyclic factor of order 8 or more; the descent agrees with the 2-part of `quadclassunit` in "
            f"{k['agree_with_quadclassunit']}; mismatches: {len(k['mismatches'])}.")
    return head + "\n\n" + table(["curve", "ω(D_K)", "Cl(O_K)[2^∞]", "2^k-rank (2^k: rank)", "v₂(h)", "2-part of h",
                                    "Rust re-check"], rows)


def t_cg_cert():
    """Unconditional subgroup of Cl(O_K) (outputs/classgroup_certificates.json), re-checked by nistcm verify."""
    path = os.path.join(HERE, "outputs/classgroup_certificates.json")
    if not os.path.exists(path):
        return "(no certificate file)"
    cert = load("outputs/classgroup_certificates.json")
    vv = VER.get("class_group_subgroups", {})
    rows = []
    for c in cert["curves"]:
        fac = " · ".join(f"{q}" + (f"^{k}" if k > 1 else "") for q, k in c["exponent_factorization"])
        wit = "; ".join(f"ℓ = {w['p']}: " + ("e" if w["order"] == c["exponent"] else f"e/{c['exponent'] // w['order']}")
                        for w in c["witnesses"])
        k = c["two_rank_genus"] - (c["exponent"] % 2 == 0)
        ok = vv.get(c["curve"], {})
        rows.append([c["curve"], f"`{c['exponent']}`", fac, wit, c["two_rank_genus"],
                     "Z/e" + (f" × (Z/2){str(k).translate(str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹'))}" if k > 1 else " × Z/2" if k == 1 else ""),
                     "yes" if c["subgroup_order_equals_h_grh"] else "no",
                     f"{c['exponent_kills_further_forms']['killed']}/{c['exponent_kills_further_forms']['tested']}",
                     "✓" if ok.get("subgroup_order_equals_h_grh") is not None and "FAILED" not in ok else "✗"])
    return table(["curve", "exponent e (GRH run)", "e factored", "orders of 𝔭_ℓ", "2-rank (genus)", "subgroup proved",
                  "order = h (GRH)", "forms killed by e", "Rust re-check"], rows)


def t_split():
    rows = []
    for c in CURVES:
        d = CM[c]
        cn = d["counts_lt_1000"]
        rows.append([c, d["smallest_split_prime"], ", ".join(map(str, d["split_primes_lt_100"])),
                     ", ".join(map(str, d["ramified_primes_lt_1000"])) or "none", cn["split"], cn["inert"], cn["ramified"],
                     d["order_lower_bound_smallest_split_class"]])
    return table(["curve", "smallest split ℓ", "split ℓ < 100", "ramified ℓ < 1000", "#split < 1000", "#inert",
                  "#ramified", "order of [𝔩] ≥ (bits bound)"], rows)


def t_galois():
    out = []
    for c in CURVES:
        rows = []
        for r in CM[c]["galois_mod_l"]:
            rows.append([r["l"], r["type"] + (" (ℓ ⎮ f_π)" if r["l_divides_index_End_over_Zpi"] else ""),
                         "`" + " ".join(f"{x}" for x in r["pi_matrix_mod_l"][0]) + "; " + " ".join(f"{x}" for x in r["pi_matrix_mod_l"][1]) + "`",
                         r["rational_l_isogenies_predicted"], pattern(r["phi_observed"]),
                         pattern(r["psi_observed"]), r["degree_of_Fp_E_l"] if r["degree_of_Fp_E_l"] else "–",
                         "✓" if r["match"] else "✗"])
        out.append(f"**{c}**\n\n" + table(["ℓ", "ℓ in O_K", "π on O/ℓO", "rational ℓ-isog.", "Φ_ℓ(j,X) factor degrees",
                                          "ψ_ℓ factor degrees", "[F_p(E[ℓ]):F_p]", "pred = obs"], rows))
    return "\n\n".join(out)


def t_lenstra():
    rows = []
    for c in CURVES:
        d = CM[c]
        g = d["lenstra_g"]
        nz = [f"{k + 1}:{x}" for k, x in enumerate(g) if x > 1]
        g2 = d["check_E_Fp2"]["g"]
        ok2 = d["check_E_Fp2"]["all_points_killed_by_exponent"] and d["check_E_Fp2"]["exponent_exact"]
        rows.append([c, ("cyclic" if g2 == 1 else f"Z/{g2} × Z/(N₂/{g2})") + (" (checked)" if ok2 else " (CHECK FAILED)"),
                     ", ".join(nz)])
    return table(["curve", "E(F_p²)", "k : g_k for k ≤ 24 with g_k > 1 (g_k = 1 elsewhere: E(F_p^k) cyclic)"], rows)


def t_twist():
    rows = []
    for c in CURVES:
        d = CM[c]
        rows.append([c, nb(d["twist_order"]), fact(d["twist_factorization"]), d["twist_largest_prime_bits"],
                     "Z/3 × Z/(N′/3)" if d["twist_g"] == 3 else ("cyclic" if d["twist_g"] == 1 else f"g = {d['twist_g']}"),
                     d["check_twist"]["nonresidue_d"]])
    return table(["curve", "bits N′ = p+1+t", "N′ factorization", "bits largest prime", "E′(F_p) structure",
                  "twist by d ="], rows)


def t_emb():
    rows = []
    for c in CURVES:
        e = EMB[c]
        ev = CM[c]["frobenius_eigenvalues_mod_n"]
        rows.append([c, fact(e["n_minus_1_factors"]), f"(n − 1)/{e['n_minus_1_over_k']}", e["k_bits"],
                     "yes" if e["exact"] else "no",
                     f"{ev[0]}, " + ("t − 1" if ev[1] == CM[c]["t"] - 1 else f"`{ev[1]}`")])
    return table(["curve", "n − 1", "embedding degree k = ord_n(p)", "bits k", "k exact (all q ⎮ n−1 checked)",
                  "eigenvalues of π on E[n] (p ≡ t − 1 mod n)"], rows)


def t_verify():
    rows = []
    for c in CURVES:
        v = VER[c]
        gal = v["galois_patterns_independent_prediction"]
        keys = ["order", "factorizations", "kronecker_and_genus", "lenstra", "min_norm", "embedding"]
        rows.append([c, v["ecpp_certificates_checked"], v["ecpp_steps_total"]] + ["✓" if v[k] else "✗" for k in keys] +
                    [f"{sum(gal.values())}/{len(gal)}"])
    return table(["curve", "ECPP certs", "ECPP steps", "#E = n", "factorizations", "Kronecker + genus", "Lenstra",
                  "min norm", "embedding k", "Galois ℓ"], rows)


def t_volcano():
    rows = []
    for v in VOL["vertices"]:
        rows.append([("**P-224**" if v["is_P224"] else f"v{v['id']}"), "crater" if v["level"] == 0 else "floor",
                     v["phi3_roots_in_Fp"], ", ".join(("P-224" if x == 0 else f"v{x}") for x in v["nbrs"]), f"`{v['j']}`"])
    return table(["vertex", "level", "roots of Φ₃(j,X)", "3-isogenous to", "j-invariant"], rows)


FILL = {"PARAMS": t_params, "FROB": t_frob, "DK": t_dk, "END": t_end, "GENUS": t_genus, "EXACT_H": t_exact_h, "CGCHECK": t_cg_check, "CGCERT": t_cg_cert, "TWOSYL": t_two_sylow,
        "SPLIT": t_split, "GALOIS": t_galois, "LENSTRA": t_lenstra, "TWIST": t_twist, "EMB": t_emb,
        "VERIFY": t_verify, "VOLCANO": t_volcano}


def main():
    src = open(os.path.join(HERE, "report", "REPORT.src.md")).read()
    out = re.sub(r"<!-- TABLE:(\w+) -->", lambda m: FILL[m.group(1)](), src)
    open(os.path.join(HERE, "REPORT.md"), "w").write(out)
    if "--md-only" in sys.argv:
        return
    body = subprocess.run(["pandoc", "-f", "gfm", "-t", "typst", "--wrap=none", os.path.join(HERE, "REPORT.md")],
                          check=True, capture_output=True, text=True).stdout
    body = body.replace("figures/", "../figures/")
    # long integers: monospace with break opportunities every 10 digits (PDF only; REPORT.md keeps them whole)
    body = re.sub(r"`(-?[0-9]{20,})`", lambda m: '#text(font: "DejaVu Sans Mono", size: 7pt)[' +
                  "\\u{200b}".join(m.group(1)[i:i + 10] for i in range(0, len(m.group(1)), 10)) + "]", body)
    body = re.sub(r"(?<![0-9`\\])([0-9]{20,})(?![0-9`])", lambda m: "\\u{200b}".join(m.group(1)[i:i + 10] for i in range(0, len(m.group(1)), 10)), body)
    head = open(os.path.join(HERE, "report", "preamble.typ")).read()
    open(os.path.join(HERE, "report", "report.typ"), "w").write(head + body)
    import typst
    typst.compile(os.path.join(HERE, "report", "report.typ"), output=os.path.join(HERE, "report", "REPORT.pdf"),
                  root=HERE)
    print("REPORT.md, report/report.typ, report/REPORT.pdf written; exact class groups:", sorted(CG))


if __name__ == "__main__":
    main()
