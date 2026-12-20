# Genus-3 P2 toy gate — round 2: a genuine reference map, the fake battery, and the disk blocker

Round 1 (PR #7060, merged) designed the fake-resistant gate for O5/P2 abstractly.
Round 2 set out to implement it natively at toy `p`. The main finding reshaped
the plan and is recorded here with the fake battery specified against the real
API; the native run is blocked by the session disk allowance. Everything is
`[pcc:unverified]`; nothing here was compiled or run in this session.

## 1. Finding: a genuine (2,2,2) P2 map already exists in the crate

The lane `research/g3_affine_isogeny_points_20261202` marks O5/P2 ("evaluate the
isogeny on the target classes as concrete divisors on the quartic") **Open** —
but that is specifically for the **affine-type** transfer (≈75.8% coverage, via a
theta/Aronhold model). For the **Smith pair-type** (≈18.6%, O4) the crate already
realises the geometric `(2,2,2)`-isogeny **on divisor classes**:

- `src/cryptanalysis/smith_isogeny.rs` — `SmithIso::image(d: &Mumford) -> PicClass`
  calls `Transfer::transfer_divisor` (Recillas' trigonal correspondence +
  canonical map `psi`), i.e. it takes an actual class `D ∈ J_H(F_p)` in Mumford
  form and produces a concrete class on the plane-quartic Picard group — exactly
  the P2 object Diem's sieve consumes.
- It is already validated by the study `smith_isogeny_divisor_map_20261018`
  (`examples/smith_isogeny.rs verify|route-s|cost`, gates T1–T8 + a counted
  transfer cost) and by `SmithIso::check_homomorphism` (additivity, kernel =
  rational 2-torsion in `S`, order annihilation) and `solve_public` (end-to-end
  DLP routed through the quartic Diem solver, certified back on `J_H`).

So the genus-3 goal already has a **genuine P2 realization for the Smith
subfamily**. This does not close O5 for the affine-type (that still needs the
theta `(2,2,2)` evaluation and is a later build), but it gives a concrete
reference map on which the round-1 gate — and crucially its **fake-rejection** —
can be exercised, which the affine-type cannot yet provide (no genuine map there
to contrast against).

## 2. The fake battery, mapped to the real `SmithIso` API

The gate is applied to `SmithIso` built from a toy Smith-positive `deg f = 7`
curve at tiny `p` (e.g. `p = 11`; `examples/smith_isogeny.rs` finds such curves
via `si::random_curve7`). Three provers of `Ψ : J_H → Pic^0(X)`:

**Arm GENUINE — Smith `Ψ` (`SmithIso::image`).** Expected: PASS.
- T1 realisation: `image(D)` returns a `PicClass` on the actual quartic `self.tf.c`.
- T2 kernel / T3 additivity / T5 order: `check_homomorphism(n, seed)` —
  `Ψ(D1+D2)=Ψ(D1)+Ψ(D2)`, `Ψ(D)=0 ⇔ D ∈ rational 2-torsion of S`, `[#J_H]Ψ(D)=0`.
- T4' well-definedness: `image(D, rng_a) == image(D, rng_b)` and equal on two
  distinct Mumford reps of the same class (the API documents `image` as
  representation-independent; the gate checks it).
- T6 end-to-end: `solve_public(G, T=[k]G)` routes to `run_diem` and recovers `k`,
  re-checked on `J_H` by `certify`.
- Cost gate: `smith_canonical::CountedTransfer` reports the per-call field-op
  count — `poly(log p)`, **no enumeration of `J_H`**.

**Arm FAKE-F — the homomorphism-on-G (`D ↦ D+K` abstractly).** Expected: REJECT.
- It never leaves `J_H`/`J_H/S`; it produces **no `PicClass` on `X`**. There is
  nothing to hand `run_diem`. It fails T1 by construction and T6 is undefined.
  This is the exact fake the owner's item names ("a gate a homomorphism-on-G
  fake cannot pass"); the gate rejects it because the image side is `Pic^0(X)`
  with its own arithmetic, not the abstract quotient.

**Arm FAKE-F'' — a brute group-iso table.** Expected: REJECT (on cost).
- Enumerate `J_H(F_p)` and `Pic^0(X)(F_p)` as groups (feasible at toy `p`), pick
  a random isomorphism respecting the prime subgroup, output `ι(D)` as a
  `PicClass`. It then passes T1, T2, T3, T5 and T6 (recovers `k`). The group-level
  checks alone do **not** reject it — which is why `check_homomorphism` is not by
  itself a P2 certificate. The gate rejects it on the **cost/locality** test: its
  construction enumerated `#J_H = Θ(p^3)`; it is not a `poly(log p)` per-divisor
  algebraic map and carries no `CountedTransfer`-style local count. This is the
  operative separator in the absence of a native genus-3 Weil pairing (the crate
  has no `Pic^0`-pairing, so the pairing form of T4 is deferred; the cost test
  replaces it and is more in keeping with the lab's fully-charged-cost rule).

**Separation summary.** T1 (must emit a real `Pic^0(X)` class) kills FAKE-F; the
cost/locality gate (must be `poly(log p)` per call with no `#J`-sized
preprocessing) kills FAKE-F''; the genuine Smith `Ψ` passes both. The group-level
gates (T2/T3/T5/T6) are necessary but, on their own, insufficient — the explicit
point of running the battery.

## 3. Blocker: the native run does not fit the session disk allowance

`crypto_lib` is a large crate; a cold `cargo build --example smith_isogeny`
reached 1.5 GB in `target/` and hit the session's writable-disk wall
(`df` avail ~1.5 GB at 100%), with a build-script panic consistent with
`ENOSPC`. The session's fixed per-session disk allowance is too small to compile
the crate, so the harness cannot be built or run here. This is an environment
blocker (like the S3/EKS wall on other lanes), not a defect in the plan.

The harness is written under `harness/` as a reference against the real API,
**uncompiled in the authoring session** — no `[pcc]` claim attaches to it until a
disk-capable session builds and runs it (round 3). At that point the three arms
above produce the JSONL evidence and the gate verdict.

**Round 2.5 (2026-12-09) — harness build-readied.** Every symbol the harness
references was verified against `src/cryptanalysis/` and four build defects were
fixed before dispatch: (i) the library crate is named `crypto`, not
`crypto_lib`, so the path dependency is bound with `package = "crypto"`;
(ii) `QArm` was unimported; (iii) `QIcParams` derives no `Default`, so the T6
arm now builds the explicit `QArm::Full` literal the `smith_isogeny` tests use
(`nb = ceil(3·√p)`, `max_lines = 2^22`, `verify_relations = true`);
(iv) `HomReport`'s `(pass, total)` tuple fields are emitted as explicit arrays.
`SmithIso::image`/`random_class` take `smith_prop24::SplitMix64` (confirmed at
`smith_isogeny.rs:48`); `tf.c.eq(a, b)` resolves to `impl PlaneQuartic`
(`plane_quartic_pic.rs:1479`); `SmithIso` fields `order`/`pts`/`tf` and
`Planted` fields `g_h`/`t_h`/`t`/`r` are public. The native build+run is
dispatched to a fresh disk-capable container; it is a toy correctness check
(gate PASS/REJECT on synthetic genus-3 curves), kept local, with no benchmark
or speed claim, and stays `[pcc:unverified]` until the run lands.

## 4. What round 2 establishes and what stays open

- Establishes: a genuine geometric P2 map exists for the Smith pair-type and is
  already validated group-level; the round-1 gate maps cleanly onto its real API;
  the fake battery and its expected verdicts are specified; the cost/locality
  test is the operative fake-separator given no native `Pic^0` pairing.
- Open: (a) build+run the battery on a disk-capable session (round 3); (b) the
  affine-type P2 (theta `(2,2,2)` evaluation) — the owning lane's actual Open
  frontier — remains unbuilt. `[pcc:unverified]`

### Round 3 — native run (2026-12-09)

The battery was built and run in a fresh disk-capable container (~50 GB free, so
the §3 disk blocker does not apply). Full output, commands, toolchain and the
arm-by-arm reading are in `RESULTS/` (`RESULTS/README.md` plus one JSONL per
run). In brief:

- The harness **compiled with no errors** against the real `SmithIso` API — the
  round-2.5 build-readiness held, no further compile fix was needed.
- The gate's **separation holds at every field tried** (`p ∈ {11, 13, 37}` and
  the canonical Example 1): FAKE-F is rejected at T1 (no `Pic(X)` class) and
  FAKE-F'' is rejected on cost, while the genuine Smith `Ψ` passes T1–T5.
- The **full GENUINE pass including T6** (end-to-end recovery, re-checked on
  `J_H`) is observed on Smith **Example 1** (`F_37`, `#J_H = 55666 = 2·13·2141`):
  planted `k = 1940` in the prime subgroup `r = 2141` was recovered. On the
  random numeric curves T6 did not recover — `p=11` fails the base-field
  admission condition (`11 | #J_H`) and `p=13/37` hit toy 2LP solver exhaustion;
  both are instance limitations, not gate behaviour.

This round added an additive `example1` mode to the harness (the numeric `<p>`
mode is unchanged) so the recovering canonical instance can be exercised
directly. Still a toy correctness check, kept local, no benchmark/speed claim;
`[pcc:unverified]`. The affine-type P2 (theta evaluation) in (b) above remains
unbuilt.
