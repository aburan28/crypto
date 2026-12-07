# B1 (m = 4, ℓ = 7) MutantXL closure — degree-4 accept probe (protocol)

Subproblem `solver.engine.mutantxl-m4` (rank 2, binding, of `ecdlp-ic`). Does the
MutantXL closure degree stay `D = 4` at `m = 4, ℓ = 7` (**accept** — the counted
ECC2K-130 row is `2^68.43` at `D = 4`, `7.62` bits below the `2^60.81` matched
rho) or jump to `5` (**kill**, `2^71.13`)? This protocol certifies the **ℓ = 7**
half of the accept. All figures `[pcc:unverified]` until a certified run lands.

Frozen spec of record:
`workspace docs/notes/ecdlp-structured-relations-20261204/branches/branch1-3-mutantxl-m4-closure-20261205.md`
§"Decisive cell — exact frozen spec". This file is the host-side runner for it.

## Frozen inputs (do not change)

- Panel `draws/b1_17_7_unsat.jsonl`, sha256
  `541e60cbb092f7e997e6fd2ebaf438004a117cf4f49b4ede80bf2e0635a0ad91`
  (12 committed unsat draws, all `m=4, ℓ=7, n=17, n_vars=62, n_eqs=51, ffd=3,
  solutions=0, outcome = at_least degree 4`). `C(62,≤4) = 597,619` columns.
- Draws measured: `--draw 0` (id 433) and `--draw 1` (id 1521).
- Binary `examples/pe_closure`, built with the frozen nightly-bootstrap recipe
  (`RUSTC_BOOTSTRAP=1 RUSTFLAGS="-Zcrate-attr=feature(atomic_try_update)"`).
- Verbatim command per draw (`run.sh` runs exactly this, nothing added):
  ```
  F4_F2_MAX_ROWS=50000000 F4_F2_MAX_COLS=50000000 \
    pe_closure --draws <panel> --draw <k> --degree 4 \
      --mode partial --batch 64 --max-cols 700000 --order low --restrict
  ```

## Verdict rule (from `pe_closure`'s one-line JSON)

Per draw at degree 4:

- `built=true, capped=false, refuted=true`  ⇒ `D = 4` on this draw (**accept side**).
- `built=true, capped=false, refuted=false, saturated=true` ⇒ `D ≥ 5` on this
  draw (**kill side**); confirm the kill with a separate `--degree 5` pass
  (NOT part of this run — see cost controls).
- `capped=true` or `built=false` ⇒ unmeasured / inconclusive.

ℓ = 7 accept-side ⇔ `refuted=true` on **both** draws 0 and 1. (The full
subproblem accept additionally needs a generated ℓ = 8 B2 pair, out of scope
here.) Score by `research/dreg_closure_m4l6_20261018/PROTOCOL.md` §4.

## Run (EKS high-memory)

`.github/workflows/dreg-m4l7-eks-highmem.yml` (sibling of the proven
`dreg-a3-eks-highmem.yml`). `stage=measure` verifies the panel sha256, restores
finished records from `results/dreg-m4l7-eks-20261205`, runs the two closures
sequentially (peak ≤ 44.6 GB ≪ 120 GiB pod), and tallies; `stage=tally`
re-emits the tally. Records sync to the results branch every 600 s and on
SIGTERM, so a Spot loss reruns only the interrupted draw.

## Cost controls (owner authorization 2026-12-05)

- Ceiling **USD 20**, scope = the ℓ = 7 degree-4 accept probe only.
- **No degree-5 kill pass in this run** (~52.6 GB, far longer; would exceed USD
  20). Dispatch a degree-5 pass separately only if budget remains.
- Charge every attempt (builds, idle node, Spot restarts, storage, transfer).
  Stop at exhaustion; do not raise caps, change pool/account/region/provider, or
  auto-retry. USD 20 ≪ the USD 200/day IsoLab allowance, so budget is not the
  limiting gate.
- `timeout-minutes: 600` hard-stops the job (~USD 5–12 worst case at the
  cpu-spot node price) well inside the ceiling.

## Dispatch gates (why this cannot be launched from a cloud dev container)

1. The job guards `if: github.ref == 'refs/heads/main'` and the OIDC trust is
   scoped to `main`, so the workflow must be **merged to crypto `main`** before
   it can be dispatched. Branch protection controls that merge.
2. The `crypto-eks-highmem` ARC scale set is checked in at
   `minRunners: 0 / maxRunners: 0` (COST_CONTROLS.md). A dispatch queues against
   no runner until an **operator activates the scale set** (kubectl/EKS identity)
   under an explicit finite allowance, and restores it to 0 after.
3. The run uses the lab's AWS **OIDC** identity (account `104186811093`); the
   credential exchange must succeed on the runner.

A container without `aws`/`kubectl` cannot clear gates 1–3, cannot run the
read-only pool check, and cannot verify the run. This file + the workflow are
the enabling artifact; the dispatch and verification are the owner-authorized
handoff.
