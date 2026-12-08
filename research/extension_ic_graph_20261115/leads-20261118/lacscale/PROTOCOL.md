# lacscale: Lanczos in the column-scaled basis (frozen protocol)

Lane `lacscale`, 2026-12-03. The commit that first adds `SOURCES.sha256` at
this path freezes this protocol, before any measured data. Every result will be
[pcc:unverified]. The draft and the development record are in `dev/`.

## 1. Lead and evidence before the freeze

After lasmall (round 13) and rankskip (round 9), linear algebra is about 6% of
the end-to-end p1009 cost (mean 0.104e12 of 1.68e12 bitops) and grows as
l^0.369 on the ladder [pcc:unverified]. In the lasmall Lanczos loop each
iteration scales the vector by the column weights twice (before A and after
Aᵀ). Tracking u = C w needs one scaling (s = C² t) per iteration, so the
products per iteration drop from about R + 8n to R + 7n [pcc:unverified].

Dev evidence [pcc:unverified, discarded]: on p1009 t0000, p1511 t0000 and
p1511 t0022, outputs and rank-check results were identical and LA bitops fell
to 0.898–0.901 of the unpatched arm (`dev/README.md`).

No novelty claim: diagonal preconditioners folded into the Krylov basis are
standard. The column scaling itself comes from the Eberly–Kaltofen
randomization already used by the lasmall operator.

### Sources checked

The research-kb knowledge base could not be queried from this container, so
there is **no research-kb receipt** (no `source_id`) for this protocol:

- no research-kb MCP tool is exposed to this session (a tool search for
  research-kb tools found none, so `kb_status`, `search_knowledge` and
  `get_source` could not be called);
- the fallback `scripts/research-kb status` exits 127 ("no executable found");
  `crypto-autoresearcher/research-kb/.venv` is not checked out here, no
  `research-kb` is on PATH, and no `catalog.sqlite` exists on this filesystem.

The planned queries were "Lanczos column scaling diagonal preconditioner
Krylov basis", "Eberly Kaltofen randomized Lanczos finite field cost per
iteration", "block Lanczos sparse linear algebra index calculus operation
count" and the negative form "column scaling Lanczos not tried". They must be
run, and their receipts added to the lane README, when research-kb is
reachable. As a substitute (not a knowledge-base receipt), a local `rg` search
of `crypto/docs`, `crypto/research/extension_ic_graph_20261115` and
`cryptanalysis/docs` for column scaling, diagonal preconditioning,
preconditioned Lanczos and scaled basis found these hits outside this lane:

| repo:path | what it says |
|---|---|
| `crypto:research/extension_ic_graph_20261115/AMENDMENT_39_SPARSE_KERNEL.md` | the Lanczos kernel uses row weights, column scaling and an RHS shift (Eberly–Kaltofen) and keeps every recurrence scalar for replay; nothing on folding the scaling into the basis |
| `crypto:research/extension_ic_graph_20261115/leads-20261118/lasmall/PROTOCOL.md` | lasmall keeps the diagonal preconditioners apart from the small-integer matrix; it also had no research-kb receipt |
| `crypto:research/extension_ic_graph_20261115/leads-20261118/SUMMARY.md` | lists `lacscale/dev` as the next frozen protocol |
| `crypto:docs/ACTIVE.md` | the round-11 line for this lane |

No hit records the change as tried and rejected here.

## 2. The change (`build/patch_lacscale.py`, active only with `LACSCALE=1` and `LASMALL=1`)

`build/patch_lacscale.py` is a byte copy of the reviewed `dev/patch_lacscale.py`
(sha256 `d1e40c832d848f142f702056558077940687bb0dedf5d6a0a9c8d70d0d0cc7e8`). It
patches `src/run50/jv_sparse_kernel.rs`; `build/build.sh` refuses to apply it
unless that file has the reviewed input hash
`27c5b0114cea4c1f0c3782e0b8812fa00f42d60365643a72435bbc3bc9da7fbe` (the
ladder and rankskip build's kernel; the rankskip patch does not touch it).

See `dev/README.md` ("The change", "Review of the counting"). Every scalar of
the Lanczos transcript, every refusal and the kernel are equal by exact algebra
mod l. The per-attempt setup (C b, C², C⁻¹ b by one batched inversion) is
charged in every attempt. Without `LACSCALE=1` the patched binary behaves as
the rankskip binary (checked by PC0).

## 3. Design

- **Targets:** the 96 ladder rows (p = 383, 661, 1009, 1511 × 24), in the
  ladder's row order, with the same public inputs (checked against the
  ladder's committed `public_sha256`) and the same collect seeds (ladder
  nonce, role `ladder-collect`, generator checked against the l1c1-cost run-1
  `build.log`). Arm A's committed `results.tsv` must list the same
  (p, index, public_sha256) in the same order.
- **Arm A:** the committed rankskip run (`../rankskip/runs/`). Its raw list
  `RAW.sha256.part*` must hash to `RAW.sha256.sha256`. Every arm-A output used
  (`dexact.jsonl.gz`, `quotient.json`, `pipeline.summary.json` of the 96 rows,
  read from the rankskip run scratch `SR`) must check against that list, and
  the committed `../rankskip/runs/results.tsv` must equal the list's
  `out/results.tsv` entry. Arm A is not re-run.
- **Arm B:** `lacscale_prepare` (`build/build.sh`: the rankskip build
  unchanged, then `patch_lacscale.py` and a third build), flags `RELROOTS=1
  FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 RANKSKIP=1
  LACSCALE=1`, one process at a time, build at `-j 1`, every build and binary
  run under the shared heavy-process lock (`LOCK`).
- p1511 t0000 and t0022 were development targets. They are kept, because
  they are ladder rows and the analysis is paired.

## 4. Gates (any failure means STOP; no verdict)

- **PC0:** on the first two ladder rows, the lacscale binary with
  `RANKSKIP=1` and without `LACSCALE` gives `dexact.jsonl` and
  `quotient.json` identical to arm A, and a summary equal to A's in full apart
  from wall-clock fields (any key ending in `wall_ns`).
- **IDENTITY:** on every row, B's `dexact.jsonl` and `quotient.json` are
  identical to A's; B's summary equals A's once `phases`, `rank_checks` and
  wall-clock fields are removed.
- **STEPS:** on every row, the checkpoint schedule (`b_count`, `rows` of each
  rank check) is equal, and every rank-check `result` is equal to A's apart
  from `counts` and wall-clock fields: method, kernel, certificate, refusal,
  legacy products, and every attempt's weights, shift, iterations, refusal and
  every Lanczos step. The per-check `native` record is a cost record and is
  not compared.
- **PHASES:** B and A list the same phases, and every phase other than
  `linear_algebra` has equal `diagnostic_priced_bitops`.
- Every B row exits 0.

## 5. Endpoints and decision rule (`analyze.py`, adapted from rankskip)

Paired by (p, index). A stratified paired bootstrap resamples targets within
each size, with the same draw for both arms (20,000 resamples, registered
seed 20261212, new for this lane). Output schema `lacscale.analysis/v1`,
tagged `"pcc": "unverified"`.

- **Primary: `R_linear_algebra`** = Σ LA(B) / Σ LA(A) over all 96 rows.
  MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else INCREASES if
  L > 1.0; else INCONCLUSIVE (L, U the 95% bootstrap limits).
- **Secondary:**
  - `R_linear_algebra@p` per size; `R_front` and `R_total` per size and
    pooled;
  - `alpha_linear_algebra_B`, its `@top` and `~norm` forms, each classed
    against 1/3 and 1/2, and `delta_alpha_linear_algebra` = α_A − α_B (the
    same for front and total);
  - the rank-check products ratio `R_rank_products` (Σ of each check's
    `counts.products`), pooled and per size;
  - per-size distance of B's total to the rho model priced at bits(p), as in
    ladder amendment 1 (registered and Karatsuba). This is the distance
    remaining, not a ranking (§5a);
  - the CPU ratio B/A per size, indicative only (arm A ran under a different
    host load), not a verdict.
- **Prediction made before the data** [pcc:unverified]: `R_linear_algebra`
  about 0.90 (REDUCES, not MATERIAL) at every size; products ratio about
  0.89; R_total about 0.98–0.995; delta_alpha about 0 (a constant factor). The
  verdict comes from the rule, not from this prediction.

## 6. Pre-freeze checks

- **Smoke test** (scratch copy of `run.sh` with the SOURCES check bypassed,
  restricted to four rows: the first two ladder rows, p1511 t0018 and t0022;
  build from this lane's `build/`, not the dev tree) [pcc:unverified, discarded]:
  the build applied the kernel-hash check and the patch; PC0, IDENTITY, STEPS
  and PHASES passed and all four B rows exited 0. Linear algebra B/A was
  0.911 (p383 t0000), 0.905 (p661 t0000), 0.900 (p1511 t0018) and 0.899
  (p1511 t0022), pooled 0.900; rank-check products ratio 0.891–0.895; R_total
  0.989–0.999. On t0018 and t0022 the refused prechecks (4 and 1) matched
  arm A's. The rebuilt `rankskip_prepare` has a different file hash from the
  committed run's (the build embeds its scratch path), and PC0 shows its
  outputs equal arm A's on the checked rows.
- **Analysis:** exercised on a synthetic 96-row arm B (arm A's rows with LA
  scaled, the four smoke rows replaced by their measured values)
  [pcc:unverified, synthetic]: `analyze.py` ran in about 5 s, wrote schema
  `lacscale.analysis/v1` with seed 20261212, returned REDUCES for a synthetic
  ratio of 0.90, and reproduced arm A's `alpha_linear_algebra` of 0.369, the
  rankskip run's arm-B value. A 49-row arm B is refused (it asserts the 96
  ladder rows).

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SL=<ladder run scratch> SR=<rankskip run scratch> \
  S=<empty dir> LOCK=<shared heavy lock> bash run.sh
```

Local only, build at `-j 1`, under the shared heavy-process lock; no paid
compute and no network use. Expected wall time about 96 × 50 s ≈ 1.5 h
[pcc:unverified].
