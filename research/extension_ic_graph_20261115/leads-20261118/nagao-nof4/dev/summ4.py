# summ4.py [IDX...]: v4 dev identity and ratios (DEV, not frozen; every output [pcc:unverified]).
# Tags in runs/tNNNN: A4 (v4 binary, F4_PRUNE unset), P4 (F4_PRUNE=3, k=6), P4k0 (F4_PRUNE=3, check off),
# P4k1/P4k5 (k = 1, 5), S4 (P4 + shadow), C4 (F4_BACKSKIP=1, no pruning), SC4 (C4 + shadow),
# P3 (v3 scratch run, if present). Frozen reference: l1c1-cost-run arm-l1c1 counted det.
# Checks: A4 == frozen on every det key (counted included); P4, S4 == frozen on every key except counted;
# S4.counted == P4.counted (the shadow charges nothing); per replay ordinal the basis hashes of A4, P4 and S4
# agree and every S4 shadow hash equals its pruned hash; P4k0.counted == P3.counted (v4 with the check off
# adds no charged work). Ratios: R_nagao, R_descent_window (P4 / A4) and the check share
# (P4 - P4k0) / P4 of the nagao component.
import gzip, json, os, sys
SP = "/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad"
D = SP + "/nagao-nof4/runs"; SRC = SP + "/l1c1-cost-run/out"
idx = [int(x) for x in sys.argv[1:]] or [0, 1, 2]
ld = lambda t, tag: json.load(open(f"{D}/{t}/{tag}-l1c1.det.json")) if os.path.exists(f"{D}/{t}/{tag}-l1c1.det.json") else None
def bh(t, tag):
    return [l.rstrip("\n").split("\t") for l in open(f"{D}/{t}/{tag}-l1c1.bhash.tsv")]
def diff(a, b, skip=("counted",)):
    return sorted(k for k in set(a) | set(b) if k not in skip and json.dumps(a.get(k), sort_keys=True) != json.dumps(b.get(k), sort_keys=True))
nag = lambda d: int(d["counted"]["components"]["nagao"]["bitops"]); win = lambda d: int(d["counted"]["window_bitops"])
out = []
for i in idx:
    t = f"t{i:04d}"
    fr = json.load(gzip.open(f"{SRC}/{t}/arm-l1c1.primary.counted.det.json.gz"))
    a, p, p0, s, p3, c, sc = (ld(t, x) for x in ("A4", "P4", "P4k0", "S4", "P3", "C4", "SC4"))
    ha, hp, hs, hc, hsc = bh(t, "A4"), bh(t, "P4"), bh(t, "S4"), bh(t, "C4"), bh(t, "SC4")
    pk = {k: ld(t, f"P4k{k}") for k in (1, 5)}
    o = dict(target=t, det_keys=len(fr), A4_vs_frozen_all_keys=diff(a, fr, ()), P4_vs_frozen=diff(p, fr), S4_vs_frozen=diff(s, fr),
             P4k0_vs_frozen=diff(p0, fr), S4_counted_eq_P4=s["counted"] == p["counted"],
             replays=len(hp), pruned_replays=sum(int(r[1]) for r in hp), rank_redos=sum(int(r[2]) for r in hp),
             span_checks=sum(int(r[3]) for r in hp), span_redos=sum(int(r[4]) for r in hp),
             hash_A4_eq_P4=[r[:1] + r[5:6] for r in ha] == [r[:1] + r[5:6] for r in hp],
             hash_P4_eq_S4=[r[:1] + r[5:6] for r in hp] == [r[:1] + r[5:6] for r in hs],
             shadow_eq_pruned_all=all(r[5] == r[6] for r in hs), shadow_compared_pruned=sum(1 for r in hs if r[1] != "0"),
             distinct_basis_hashes=len({r[5] for r in hp}),
             nagao_A=nag(a), nagao_P=nag(p), nagao_P_k0=nag(p0), window_A=win(a), window_P=win(p),
             R_nagao=round(nag(p) / nag(a), 5), R_descent_window=round(win(p) / win(a), 5), R_nagao_k0=round(nag(p0) / nag(a), 5),
             check_share_of_nagao_P=round((nag(p) - nag(p0)) / nag(p), 5),
             R_nagao_k1=round(nag(pk[1]) / nag(a), 5), R_nagao_k5=round(nag(pk[5]) / nag(a), 5),
             C4_vs_frozen=diff(c, fr), SC4_vs_frozen=diff(sc, fr), SC4_counted_eq_C4=sc["counted"] == c["counted"],
             hash_A4_eq_C4=[r[:1] + r[5:6] for r in ha] == [r[:1] + r[5:6] for r in hc],
             shadow_eq_backskip_all=all(r[5] == r[6] for r in hsc), nagao_C=nag(c), window_C=win(c),
             R_nagao_backskip=round(nag(c) / nag(a), 5), R_descent_window_backskip=round(win(c) / win(a), 5),
             nagao_k1=nag(pk[1]), nagao_k5=nag(pk[5]))
    if p3 is not None:
        o["P4k0_counted_eq_P3"] = p0["counted"] == p3["counted"]
    out.append(o)
S = lambda k: sum(o[k] for o in out)
summ = dict(targets=len(out), R_nagao_sum=round(S("nagao_P") / S("nagao_A"), 5), R_descent_window_sum=round(S("window_P") / S("window_A"), 5),
            R_nagao_k0_sum=round(S("nagao_P_k0") / S("nagao_A"), 5), check_share_of_nagao=round((S("nagao_P") - S("nagao_P_k0")) / S("nagao_P"), 5),
            R_nagao_k1_sum=round(S("nagao_k1") / S("nagao_A"), 5), R_nagao_k5_sum=round(S("nagao_k5") / S("nagao_A"), 5),
            R_nagao_backskip_sum=round(S("nagao_C") / S("nagao_A"), 5), R_descent_window_backskip_sum=round(S("window_C") / S("window_A"), 5),
            replays=S("replays"), pruned_replays=S("pruned_replays"), rank_redos=S("rank_redos"), span_checks=S("span_checks"), span_redos=S("span_redos"),
            all_identity=all(not o["A4_vs_frozen_all_keys"] and not o["P4_vs_frozen"] and not o["S4_vs_frozen"] and o["S4_counted_eq_P4"]
                             and o["hash_A4_eq_P4"] and o["hash_P4_eq_S4"] and o["shadow_eq_pruned_all"]
                             and not o["C4_vs_frozen"] and not o["SC4_vs_frozen"] and o["SC4_counted_eq_C4"] and o["hash_A4_eq_C4"]
                             and o["shadow_eq_backskip_all"] for o in out), pcc="unverified")
print(json.dumps(dict(summary=summ, per_target=out), indent=1))
