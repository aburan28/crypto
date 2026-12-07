# G5 independent replay of S_L and the label

`replay.py` is a second implementation of the chi_18 evaluation (pure Python 3, standard library only), written by a separate agent for gate G5 of `../PROTOCOL.md`. From (p, f, L_subsets, t) alone, it recomputes `val` = S_L, `c` = f(t) mod p, and `label` = chi(-1) chi(c) chi(val). It then compares them with the record.

Usage: `python3 replay.py --data FILE [--curves N] [--formula PATH] [--selfcheck K] --out OUT.json`.
Every evaluation asserts S_L ∈ F_p.

## Implementation and conventions

- **Tower.** Fq = F_p[x]/(f), q = p^7. K1 = Fq(s), s^2 = n, with n the least nonsquare in F_p. K2 = K1(r), r^2 = m0 + s, with m0 the least value such that m0^2 - n is a nonsquare in F_p. K2 = F_{p^28} contains ζ8 and a fourth root of every element of Fq. Square roots: Tonelli-Shanks in Fq, the norm method in K1, and division by m for K1 nonsquares.
- **Labels.** e_i = z^{p^i} for labels 0..6, with z = x mod f. Label 7 is ∞.
- **Even model.** x = t + 1/u, so u_i = 1/(e_i - t) and u_7 = 0.
- **Placement.** σ is the lexicographically first of the permutations of 0..7 that map `report.L_subsets` of the formula onto the record's `L_subsets` exactly, as sets of sets. There are always 168 of them. Then E_k = u_{σ(k)} ("forward").
  - The inverse convention, E_k = u_{σ^{-1}(k)}, puts S_L outside F_p on 96/96 evals of the first 3 curves per p of the reference. See `validation_ref_inverse_convention.json`.
- **Formula.** ρ_ij = (E_j - E_i)^{1/4} with arbitrary roots, and S_L = Π_factors Σ_terms ζ8^k Π ρ^e, from `f_001000.json`.
- **`--selfcheck K`.** On the curves with index < K at each p, four checks must give the same value:
  - fresh random fourth roots and a random primitive ζ8;
  - ζ8 → ζ8^3;
  - another random σ out of the 168;
  - the second formula `f_110111.json`.
- **Field comparison.** `c` and `label` are compared only on rows that carry `label`, which means the new data. In the reference, `c` has another meaning, so only `val` is compared there.

## Results

- **`validation_ref.json`.** All 1,600 reference rows (800 curves, p = 17..47), 1,680 evals.
  - 1,680/1,680 val match, with 0 mismatches.
  - Self-check: 64/64 pass, on the first 2 curves per p.
  - First-eval labels: +1: 803, -1: 753, 0: 44. These are the reference's headline counts.
  - Wall time 146 s.
- **`g5_p509.json`.** The first 50 curves of `main_p509_s20261204.jsonl`, read while the job was still running. The input is the first 108 complete lines, sha256 `4d3372f8…` (in the file).
  - 100 rows and 120 evals.
  - val, c and label each matched 120/120, with 0 mismatches.
  - Self-check on the first 10 curves: 40/40 pass.
  - First-eval labels: +1: 42, -1: 58, 0: 0.
- **`g5_p101.json` and `g5_p251.json`.** Run by the parent session once those data files were complete (`--curves 50 --selfcheck 10`). Each: 100 rows, 120 evals, val/c/label all 120/120 match, 0 mismatches, self-check 40/40, `pass` true. Together with p = 509 this is the full G5 sample of 360 codomains, all agreeing.

## Runtime

About 0.07 s per eval at p ≈ 40 and about 0.10 s per eval at p ≈ 500, on one core of the 4-vCPU session host while 4 native jobs were running. A row has 1 or 2 evals; the G5 run at p = 509 averaged 0.12 s per row, and 28 s for 100 rows. This is a development host and the figures are not a timing claim.

## Files read

- `../PROTOCOL.md`
- `../data/main_p{457,509}_s20261204.jsonl` and `../data/jobs.txt`, `../data/run.log` (read only)
- `../../g3_affine_twist_20261121/{PROTOCOL.md,RESULTS.md,ERRATA.md}`
- `../../g3_affine_twist_20261121/formulas/f_001000.json` and `f_110111.json`
- `../../g3_affine_twist_20261121/data/main.jsonl`

## Forbidden files

I did not read `../native/`, nor the reference's `fpeval.py`, `run.py`, `smith.py`, `thetalib.py`, `derive.py`, `analyze.py` or `dev/`, nor `research/g3_transfer_gates_20261120/`, in any form. That covers cat, grep, Read and import. Directory listings showed only file names.
