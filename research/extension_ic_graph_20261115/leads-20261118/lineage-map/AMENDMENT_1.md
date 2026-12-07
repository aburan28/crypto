# AMENDMENT 1 — lineage-map composition protocol (pre-data)

Frozen with this amendment before any frozen-run data exists. It changes no
endpoint, gate intent, target, input, flag set, decision rule or prediction;
it resolves three internal tensions the protocol text left open and records
the development measurements that preceded the run (disclosed below).

## A1. PC1 vs F-acc (the internal tension)

PROTOCOL.md §1 (F-acc) charges the `roots_by_incidence` modular counters in
every arm, and §3 (PC1) requires arm A to equal the qsplit run's committed
arm-B values. The committed values were produced **without** the F-acc
charge, so a charged arm A cannot equal them. Resolution:

- **PC1** is checked on **arm A** — the frozen chain binary (`arm_a_prepare`,
  built by `build/build_chain.sh` from the pinned lane sources, with no
  F-acc and no STICK patch) — against `../qsplit/runs/results.tsv` per
  target: relations == col 6, front == col 7, descent == col 8, LA == col 13,
  public_sha256 == col 11. All 128 targets must reproduce exactly
  (reproduction is the behavioral guarantee; see A5).
- **F-acc** applies to **arms B and C** (the new binary
  `arm_bc_prepare` = chain + `patch_facc.py` + `patch_stick.py`), so the
  C/B ratio is not lower-bounded on the incidence term.
- The **F-acc delta** (relations(B) − relations(A), per target and summed)
  is reported as an accounting correction (AGENTS.md §3 class: accounting —
  the numbers change, the algorithm does not; no gain claimed).

## A2. PC0 wording

PROTOCOL.md §3 PC0 says the patched binary without the cut flags gives
"outputs and phase costs identical to A's". With F-acc on the new binary,
phase costs differ from arm A by the F-acc delta by construction. PC0 is
checked as: `dexact.jsonl` and `quotient.json` byte-identical between B and
A; non-cost summary fields equal; `rank_checks` equal (wall-stripped). The
cost comparison between arms happens at IDENTITY/R_relations, B vs C.

## A3. Binary-hash check (cross-host deviation)

PROTOCOL.md §2 says arm A's hash is checked against `../qsplit/runs/build.out`.
Rust binaries embed build paths; the hash is not reproducible across hosts
(the `lacscale` lane recorded the same: "the rebuilt rankskip binary's hash
differs, because the build embeds its scratch path. PC0 output equality
anchors the arms"). Replaced by:

1. every lane's `SOURCES.sha256` verified before patching (`build_chain.sh`);
2. PC0 output equality (arm B without STICK == arm A outputs);
3. PC1 cost reproduction on all 128 targets (bit-exact counted costs).

## A4. SCREEN-SELFTEST realization

PROTOCOL.md §3's SCREEN-SELFTEST (A's parity self-test ported to B's line
structure, ≥ 1,024 planes) is realized by the per-target IDENTITY gate on
all 128 frozen targets: each target enumerates on the order of 10^5–10^6
B-planes through `lines_for_b_hint`, so byte-identical `dexact.jsonl` /
`quotient.json` across 128 targets exercises the screened line set against
the unscreened one on far more than 1,024 planes. Development identity was
additionally checked on t0000 and t0001 before the run (disclosed below).

## A5. Bootstrap seed

Frozen: 20,000 resamples, paired cluster bootstrap over targets, seed
**20261217** (recorded in `run.sh` before the run).

## A6. Development record (disclosed; pre-run, on t0000/t0001 only)

The protocol was frozen before any patch existed. The first implementation
iterations were measured on the two development targets and are recorded
here so the run's verdict is not mistaken for a first-try result:

| iteration | placement / screen | t0000 R_relations |
|---|---|---:|
| v1 | hook in `lines_for_b_hint`; A's full screen incl. the `gcd(rest, x^{p^2}-x)` machinery | 1.059 (net loss) |
| v2 | hook in `factor_lazy_quads` after the DEGSKIP test; still computes g2 | 1.046 (net loss) |
| v3 | v2 minus the g2 machinery: at the placement, `quads` is empty and the quadtab invariant (the quads path's DDF loop starts at d = 3 because the table removed the degree-1/2 factors) makes gcd(rest, x^{p^2}-x) = 1 structural, so the verdict rests on the fused Euclidean pass alone (plus A's xp4 test on the dr=8, disc_sq branch) | **0.934** |

t0001 (v3): 0.940. Identity (byte-identical outputs) held in every
iteration. The v1/v2 losses are consistent with the mechanism analysis: on
B's chain (frobsplit + quadtab + degskip), the cases A's screen saves are
already partly cheap, and a screen that runs on every B (v1) or pays the
full Frobenius-machinery analysis (v2) costs more than it saves; v3 confines
both the overhead and the analysis to the column-computing subset and removes
the redundant g2 computation. The frozen prediction (R_relations ≈ 0.93–0.98)
is unchanged and was made before this table existed; the verdict comes from
the rule on the 128-target run, which remeasures t0000/t0001.

## A7. Run matrix

Per target, three arms in a rotating order (position-dependent, so no arm
systematically follows another in time):

- **A**: `arm_a_prepare` (chain, frozen config), ten flags — PC1 subject.
- **B**: `arm_bc_prepare` (chain + F-acc + STICK patch), ten flags, no
  STICK env — PC0 subject vs A.
- **C**: `arm_bc_prepare`, ten flags + `STICK=1` — IDENTITY/RANK subject vs
  B; the synthesis arm.

Outputs: `dexact.jsonl`, `quotient.json`, `pipeline.summary.json` per arm;
`results.tsv` one row per target; `analysis.json` the verdicts.
