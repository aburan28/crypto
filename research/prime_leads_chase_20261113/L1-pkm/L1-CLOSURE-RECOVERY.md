# L1 closure source recovery — final report (read-only investigation, 2026-12-18)

> **Provenance.** Recovered by a read-only investigation subagent
> (`ses_d730a0cb2ffefWzEbSkiZi1w45`, reported 2026-12-19); committed to the
> repo verbatim as the Goal 5 prerequisite gap record. The investigation
> touched no tracked file. Supersedes the "No global absence claim"
> qualifier in the 2026-11-13 session log: the absence is now a
> full-scan result, not an unverified assertion. The two pins below are
> recorded in `MANIFEST.sha256` at commit `cdbe973574`, lines 19–20; any
> copy that ever resurfaces must hash to those pins to be accepted
> (§6 re-import rule).

## 1. Verdict

**UNRECOVERABLE.** The two pinned files

- `research/prime_leads_chase_20261113/L1-pkm/closure/src/main.rs`
- `research/prime_leads_chase_20261113/L1-pkm/closure/Cargo.toml`

never existed in any artifact examined: the crypto git object store (every ref,
reachable and unreachable), every worktree on disk, every tarball, GitHub
(code search, commit search, PR refs and file lists), RunPod (pod and network
volumes), agent session stores (Claude/Codex/Delphi/OpenCode), the artifact
store, or the repaired interrupted-fetch packs. The closure existed only in the
working tree of the machine that ran the 2026-11-13 session and on RunPod pod
`bdr-chase-big`; both copies are gone.

## 2. Pins vs computed

| File | Pinned sha256 (full, MANIFEST.sha256 lines 19–20) | Computed | Status |
|---|---|---|---|
| `closure/src/main.rs` | `d045562b147a294cccf75308a9223ba8422ded5351fd35e1a1abdac84b7a7537` | no candidate found anywhere | MISSING |
| `closure/Cargo.toml` | `181ccc86f564594beb0aa41d9cafa467ec14a4d9e237da29e8c2c767ca02cb05` | no candidate found anywhere | MISSING |

All 296 `closure/src/main.rs` files on disk (main checkout, ~150 worktrees,
/tmp + /var/tmp + audit + .T834) dedupe to exactly **3 distinct hashes**, none
matching the pins:

| sha256 prefix | count | crate | committed? |
|---|---|---|---|
| `93e1bbec4971b02a…` | 88 | `research/pkm_torus_tower_20261114/closure/` (`pc_closure`) | yes (1e85fdf181) |
| `2e96292766bb1206…` | 125 | `tools/torus-affine-closure/` | yes (HEAD, 58633ba01f) |
| `856136335405d7d2…` | 83 | `experiments/ic-ideas-solver-gates-20261008/a1_n53_closure/` | no (Oct experiment, worktree-only) |

None is the L1 closure. No `pcclosure*` build artifact exists in
`~/.cargo/bin`, any `target/`, or anywhere on disk.

## 3. Negative-evidence chain (what was searched, with results)

1. **Git object store** (crypto repo): all 427,851 blobs < 200 KB via
   `git cat-file --batch-all-objects --batch-check` (includes unreachable
   objects) → **zero** matches for either pin prefix. The files were never in
   the object store.
2. **Full history**: `git log --all` over `L1-pkm/closure/*`, `L1-pkm/runs/*`,
   `L1-pkm/pod/*`, `L1-pkm/pod_out/*` → **zero commits ever touched these
   paths**.
3. **Worktrees/disk**: 296 closure main.rs paths hashed → 3 distinct hashes
   (table above), no matches.
4. **Stashes**: 4 stashes, none touch closure/L1-pkm paths.
5. **kb-sources**: `kb-sources/crypto` has no L1-pkm closure in any ref;
   `kb-sources/crypto` has 2 pull refs, neither contains `closure/`;
   `crypto-autoresearcher` has no L1-pkm dir.
6. **Other local repos** (cryptanalysis, cryptanalysis-make-install, msolve,
   conductor, artifacts): zero L1-pkm files; the artifacts repo's full blob
   store (163 blobs < 200 KB) scanned → no matches; `store/sha256/` (124
   entries) contains no pin files; `studies/` has no L1/PKM/closure study.
7. **GitHub**: code search for the pin hashes → only `MANIFEST.sha256` and
   `NEXT_TEST.md` (both the pin *references*); commit search "L1-pkm closure"
   → only `cdbe973574`; PR #4051 (3 commits: cdbe973574, 4737ae6dc6,
   e2246dd8fd) file lists contain no closure source; PR file lists for
   4027/4035/4055/4077/4089/4091/4098 (the Nov 13–18 window) → no hits;
   598 PRs created 2026-11-13..18 listed, none carries the source; 17 fetched
   PR refs scanned → clean.
8. **RunPod**: pod `bdr-chase-big` terminated and removed from the API
   (~28 pods listed, none matching; 2 unrelated pods RUNNING); **no network
   volumes** (`myself.networkVolumes` = []). Pod-local state is unrecoverable.
9. **Agent session stores**: Claude projects (all Dec, no Nov transcripts;
   grep for L1-pkm/d045562b/pc_closure → none), Codex sessions (Dec 8 mentions
   are citations of committed files only), Delphi (none), OpenCode DB (covers
   2026-12-06→12-18 only; all pin mentions are this investigation). The
   2026-11-13 session log itself records the recovery state: "repository-wide
   recovery not yet attempted. No global absence claim." (now superseded by
   this report).
10. **Interrupted-fetch tmp_packs** (`.git/objects/pack/`):
    - `tmp_pack_HaaHx5` (63 MB, Dec 10): repaired in scratch (appended missing
      sha1 trailer), indexed (350,999 objects) — contains **0 blobs** (only
      commits/trees), so vacuously clean.
    - `tmp_pack_zsDlra` (5.3 GB) and `tmp_pack_qc4kKN` (5.9 GB), Dec 17:
      truncated mid-pack on disk (fetch died). Repaired by walking to the last
      complete object, patching the header count, appending the correct sha1
      trailer: **807,028 / 865,492** and **824,750 / 865,802** declared
      objects recoverable (93.2% / 94.1%); all raw blobs < 200 KB scanned for
      the pins → **0 matches** (zsDlra: 367,103 blobs / 4.43 GB; qc4kKN:
      383,173 blobs / 4.62 GB, 2026-12-18 ~23:30Z).
    - Caveat: the last ~6–7% of objects in these two packs do not exist
      anywhere on disk. These are Dec-17 fetch artifacts; since the closure was
      never committed to any ref (item 2), it could not legitimately be inside
      them — this is belt-and-braces.
11. **Tarballs**: 87 `out_final.tgz` on disk are all the
    `research/ic_gpu_measure_20261112/raw/` file (single hash
    `17997e93db6c1d10…`), none matches the L1 pin
    `4e146234f70f2912ee1ef00df6763e5c663504943a19c82d7bd5cc5ecb36fe73`. No
    other L1-related archives exist.
12. **Pod helper scripts** (`cjob.sh`, `cjob2.sh`, `job.sh`, `recap.sh`,
    `slotA.sh`, `slotB.sh`, `status.sh`, `stopmine.sh`, `genall.sh`,
    `local_batch.sh`, `cell.sh`, `local2.sh`, `local3.sh`): full-disk find →
    **zero hits**. They existed only on the pod.
13. **Vault**: inert ("No path is encrypted yet"), no `.vault/` in the crypto
    repo; all relevant content is plaintext — no unlock helper needed, no
    ciphertext blocks recovery.

## 4. Provenance (what happened, for re-import records)

- Commit `cdbe973574a4b8c386de017646bd18432ca2cf4e` (2026-11-13, "Prime-field
  ECDLP lead chase: five labs, evidence and checks (all [pcc:unverified])",
  author "Claude", PR #4051, isogeny-labs/crypto) committed
  `research/prime_leads_chase_20261113/L1-pkm/MANIFEST.sha256` pinning **103
  files**, but only **33** L1-pkm files were actually committed.
- The 91 non-committed pins (closure source ×2, pod scripts ×7,
  `pod_out/out_final.tgz`, ~70 `runs/*` outputs, 5 local helper scripts, and
  AMENDMENTS.md content) described the **pod working state**, not the git tree:
  AMENDMENTS.md A1 names RunPod pod `bdr-chase-big` (L1 share 24 threads /
  200 GB, msolve 0.6.5-1build2, Ubuntu 24.04) for the memory-bound cells.
- The closure binary ran in variants `closure`/`closure2`/`closure3`
  (`decisive/progress.txt`, from 2026-11-13T00:55Z); results were archived on
  the pod into `pod_out/out_final.tgz` and the surviving evidence is the
  committed `decisive/*.closure*.jsonl` records.
- The pod was terminated and removed → its copy is gone. The local copy was
  already missing by 2026-11-14 (session log line ~10742: "recover or replace
  the L1 closure source, then panel A" — open item).
- Consistent with this, **AMENDMENTS.md fails its own pin**: pinned
  `675d1c5fecfaa8e82d9851b14b3dae32e8264529f912a91ca571e7a719cc221c`, but it
  hashes `8badea542e98aadc…` at cdbe973574, 1e85fdf181, 353f430f91 and HEAD
  alike. The manifest was pinned from pod state, so several pins never matched
  any commit.
- Pins that **do** verify against committed content: `PROTOCOL.md`
  (`cd7ea967da90c19ea612e7b080d56687fb3ad5d35de06a7b2d66b09d14df21b7`) and
  `scripts/gen.py`
  (`0b4c781c3be5a99f51532ee116e9da9e6b7a2458958b7e2e5c650bbe41e97d2b`).
  Overall manifest status: 12 OK, 91 BAD/missing.

## 5. Native replacement specification

Prerequisites text (`research/prime_norm_rank_20261112/cost-floor-report/NEXT_TEST.md`
lines 10–22) allows: "Alternatively provide an independently checked native
replacement", provided the identities below are preserved. Sources for the
spec: `PROTOCOL.md` (pin verified), `scripts/indep_closure.py` (pin verified),
`scripts/gen.py` (pin verified), committed `decisive/*.jsonl` records, and the
torus `pc_closure` crate as the CLI/dependency template.

### 5.1 Frozen algorithm (PROTOCOL.md, sha256 cd7ea967… verified)

- Ring: tower normal form `F_p[Z/2^t]^{⊗m}[u_0..u_{k-1}]`, `k = max(m−2, 0)`,
  Z a primitive 2^t-th root of unity; requires `(p−1) mod 2^t == 0`.
- Block monomials: m blocks with exponents `e_i ∈ [0, 2^t)` (mod 2^t); the
  degree of block monomial `y_{i,0}^e` is **popcount(e)**. Auxiliary variables
  `u_j` are ordinary polynomial variables: degree = exponent. Total degree of a
  monomial = `Σ_i popcount(e_i) + Σ_j exp(u_j)`.
- Generators: Semaev S3 chain in tower normal form (the `polys` field of the
  gen.py system JSON), coefficients mod p.
- `W_D` = smallest F_p-linear space containing the generators and closed under
  `h → NF(v·h)` for every variable v and every `h ∈ W_D` with `deg h ≤ D−1`.
  Variables: `m·t` block variables (block i, power-of-two step j: `v = i·t + j`
  acts by adding `2^j` to block exponent e_i mod 2^t) plus k auxiliary
  variables (add 1 to the u_j exponent). This is exactly
  `scripts/indep_closure.py`'s `mulv` loop, to a fixpoint with full RREF.
- Certified D = least D with `1 ∈ W_D`; exactness certificate is
  `1 ∉ W_{D−1}` (computed exactly, full closure). A run stopped by
  memory/time at degree D' with `1 ∉ W_{D'−1}` complete reports `D ≥ D'`
  (censored), never more.
- Equals the raw-presentation PC closure at degree D ≥ 4; msolve's F4 solving
  degree is an upper bound for it (AMENDMENTS.md A2).

### 5.2 Input/output contract

- Input JSON (as produced by `scripts/gen.py`, consumed by
  `scripts/indep_closure.py`): `{"p": int, "m": int, "t": int, "k": int
  (optional, default max(m−2,0)), "polys": [[ [monomial_key, coef], ... ],
  ...]}` where `monomial_key` is a list of m+k exponents (m block exponents +
  k aux exponents), coefficients integers mod p.
- Output: JSONL, one record per level/degree D with exactly the fields of the
  committed `decisive/*.closure*.jsonl`:
  `level, candidates, zero, new_pivots, pivots, cols_le_D, entries, secs,
  total_secs, one_in_W, aborted, vmhwm_kb, pivots_by_deg` (per-degree pivot
  histogram), plus a final summary record carrying `certified_D` or
  `censored_D_ge` (torus `pc_closure` pattern).
- CLI template (torus `research/pkm_torus_tower_20261114/closure/`):
  dependencies serde + serde_json only; release profile
  opt-level 3 / lto / codegen-units 1; usage
  `pc_closure --system FILE [--dmin D] [--dmax D] [--out FILE] [--quiet]`;
  per-cell invocation pattern per `scripts/run_grid_native.sh`
  (`--dmax` set by a column-count budget; timeout; exit code + progress line).

### 5.3 Validation obligations (NEXT_TEST.md + CONTINUATION_PROTOCOL.md A2/A3)

- Cross-check against the independent dense implementation
  (`scripts/indep_closure.py`, dict monomials / full RREF / fixpoint) on tiny
  cells; the two representations must agree on rank, one_in_W and D.
- Positive controls must reproduce exactly: **m=2 → D=5 (t ≥ 6), m3 t3 → 6,
  m4 t2 → 6, m4 t3 → 7** (PROTOCOL.md Controls).
- Planted (consistent) targets must show no spurious `1` (the committed
  planted controls: `decisive/p16801793_m8_t3_s1_planted.closure3.jsonl`).
- Byte-identical polynomial inputs between the pinned generator (gen.py, pin
  verified) and the replacement run; preserve exact curve/subgroup/target/
  factor-base identities; do not execute inherited Python research code (any
  new generator/checker is native; indep_closure.py is a cross-check only).
- Cross-check polynomial identities, tower normal form and filtered-basis
  degree semantics before treating a nonmembership output as a degree
  certificate.
- Field family: binary Kummer base needs `2^t | p−1`; no extrapolation to
  arbitrary prime fields without a construction and its cost.
- Censoring discipline: time/RAM caps are censored, not higher-degree proofs
  (NEXT_TEST.md workload separation).

## 6. Follow-up needs

1. **AMENDMENTS.md pin mismatch** (pinned `675d1c5f…`, actual `8badea54…` at
   every commit): decide whether to re-pin from the committed content or
   annotate the manifest as pod-state. Same applies to the other missing pins.
2. **89 remaining manifest-missing files** (pod scripts ×7, `runs/*` outputs
   ×~70, `pod_out/out_final.tgz`, `scripts/cell.sh`, `genall.sh`, `local2.sh`,
   `local3.sh`, `local_batch.sh`): same pod-only provenance, now confirmed
   absent from disk and git. The committed `decisive/*.jsonl` records are the
   surviving evidence; the raw `runs/*` outputs are lost.
3. **Decisive cell D(8,3)** (m=8, t=3, p=16801793, seed 1): currently
   certified only as `D ≥ 9` (level-8 complete without 1; level 9 censored
   after 3 h / ~132 GB, D83_VERDICT.md). A native replacement with better
   memory behaviour could complete the level-9 closure and either certify
   `1 ∈ W_9` (exact D=9) or `1 ∉ W_9` (D ≥ 10).
4. **Panel A** (CONTINUATION_PROTOCOL.md A2/A3) prerequisite: recover-and-pin
   is impossible; the independently checked native replacement of §5 is the
   only path, and it must pass §5.3 before Panel A may run.

## 7. Re-import provenance (if a copy ever resurfaces)

Repo `isogeny-labs/crypto` (local `/home/adamburan/work/crypto`, GitHub
mirror). Path `research/prime_leads_chase_20261113/L1-pkm/closure/`. The
authoritative pin record is `MANIFEST.sha256` at commit
`cdbe973574a4b8c386de017646bd18432ca2cf4e` (lines 19–20); any recovered file
must hash to `d045562b…` / `181ccc86…` to be accepted. No other commit,
branch, PR or remote ever contained these paths.