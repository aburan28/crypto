# ladder amendment 1: rho priced at each size's width

Committed 2026-12-03, while the frozen run was in progress (progress at commit: `14 383 spent=1948.817`). Its analysis had not run, and no per-size result had been read. Every number here is [pcc:unverified].

## The error

PROTOCOL.md §6 says that bitop/v1 prices an F_p product the same at every size on the ladder, so the per-step rho price is constant. That is false. bitop/v1 prices F_p primitives at b = bits(p):
- product: 2(b² + 5b(b − 1)) + 13b bitops;
- addition: 13b;
- inversion: 26b².

The ladder has b = 9, 10, 10, 11. A dev agent exploring the descent pointed this out. It also found that the F_p products per descent residual stay constant across sizes, so bitop growth there comes only from the width [pcc:unverified].

## What changes

`amendment-1/analyze_a1.py` is the frozen `analyze.py` with two changes. The frozen `analyze.py` is not edited: the runner still produces its `analysis.json`, and both are reported.

1. **Rho is priced per target at b = bits(p).** The per-step operation mix comes from `../rho-fold/README.md`, at batch 1 with negation:
   - registered: 245 products + 216 additions + 1 inversion + 6,199 bookkeeping bitops;
   - Karatsuba tower: 139 products + 261 additions + 1 inversion + the same bookkeeping.

   At b = 10 these give exactly 338,229 and 213,699, which the script asserts. At b = 9 and 11 the registered price is 278,332 and 404,058.
2. **A second exponent is added, named `<phase>~norm`.** It divides each size's mean cost by mul(b)/mul(10) (0.812, 1, 1, 1.207) before the fit. This approximately removes the width term, which is about +0.04 to +0.05 in the exponent.
   - The correction is approximate: phases also contain additions and word operations, whose price grows more slowly with b.
   - The bitop exponent stays the primary reading. The `~norm` value is a sensitivity reading.

Nothing else changes: the targets, the controls, the classification thresholds and the bootstrap.

## Command

```
python3 -I amendment-1/analyze_a1.py <S>/out/results.tsv <S>/out/analysis-a1.json
```
