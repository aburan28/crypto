# Pricing the μ_B splitter build cost: A2 closes negative as a cost lead (2026-12-13)

**What this is.** A desk note closing goal-tree node **G2.3** (`mythos-run-rho/GOALS.md`,
child of G2 = lead A2 `IDEA-20261109-61a2cf`, the μ_B splitter tower): "write the build
cost into a priced cost model; if build ≥ tower saving, close A2 negative. This is a desk
task, no compute." It also updates the B-row status of lead A2 in the 2026-12-12 ledger
(`mythos-run-rho/LEADS.md` §Tier A A2).

**Classification.** Desk cost-pricing argument over the program's recorded numbers. No
algorithm, no measurement, no compute. Every step is tagged `[derived]` (checkable from
this text), `[measured]` (a recorded repo number, cited by path) or `[literature]`.
Numbers quoted from the repository stay `[pcc:unverified]`.

**Sources checked (KB).** research-kb revision
`d47bbc4827ae4884b5df841f6110b2f2` (last refresh 2026-11-20, lexical only). Queries:
"SUBEXP-1 vanishing morphism bound finite field" (shared with the B1 note), "Kummer coset
factor base prime field index calculus decomposition", "radix versus levels solving degree
tower". Accepted for program context:
`source:1d1daefdad3a28eb161f9db5688035c8`
(crypto:research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_BARRIER_MAP_20261104.md §3, §6.1)
and `source:13c233fff93bab742d135ed6c12bb7b6`
(crypto:research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md). Primary sources read
in full: `research/notes/ecdlp-general/RESEARCH_PRIME_FIELD_BARRIER_MAP_20261104.md` §3
(the k-SUM framing, slope floor, under-rho condition) and
`mythos-run-rho/TRANCHE-A.md` §A2 (the splitter construction and its cost).

**Coordination.** This note is independent of the radix-vs-levels discriminator (A1/G3),
which another session owns, and of the B1 note (crypto#8052), which this session landed.
It is a new draft PR on `opencode/a2-build-cost-pricing-20261213`, conductor task to be
claimed before editing.

---

## 1. The lead and what "closing" means

**Lead A2** (`mythos-run-rho/LEADS.md` Tier A): the kernel polynomial of a cyclic B-isogeny
on an auxiliary curve E′ is a complete splitter over F_p, so the resultant tower
`V = x(R′ + ⟨Q⟩)` (|V| = B) runs on primes where `p − 1` has no divisor near `N^{1/m}` —
removing the biggest practical obstruction to the roots-of-unity factor-base family
(ENC-0.1/0.2, which need `v₂(p−1)` or rational `2^t` torsion).

TRANCHE-A already established the two facts this note prices around:

- **Splitting is true** `[measured]`: on safe primes `p = 10007, B = 23` and
  `p = 100043, B = 47`, the x-kernel has `(B−1)/2` distinct roots in F_p and `|V| = B`
  (`mythos-run-rho/TRANCHE-A.md` §A2, scripts `a2_isogeny.py`, `a2_cm.py`).
- **Construction cost is not charged by the lead** `[measured/derived]`: random search
  needs ≈ B curve-order computations; the CM shortcut needs `4p − t² = D f²` with small D,
  whose density at 256 bits is ≈ `10^6 / 2^129 ≈ 2^-109` over only ≈ `4p^{1/3}` candidates
  (TRANCHE-A §A2).

G2.3 asks whether that build cost is ever worth the tower's saving at the sizes that
matter. The verdict rule is the goal tree's: **close A2 negative iff build ≥ tower saving.**

---

## 2. The priced cost model

The program's comparison unit and boundaries are those of
`RESEARCH_PRIME_FIELD_BARRIER_MAP_20261104.md` §3 and the rho-parity ledger:

- **Rho-parity budget** `[measured]`: `2^64.92` expected group operations / 73,435 core-years
  for ECCp-131 at the pv131 rate (`mythos-run-rho/LEDGER.md` §R2, certified by `run-rho5`).
  At a 256-bit prime the same law gives rho ≈ `2^128 · const` (√N, N ≈ 2^256).
- **k-SUM bound** `[literature: k-SUM/3SUM conjecture, barrier map §3]`: decomposing a
  target against a size-B pseudorandom factor base at arity m costs `B^{⌈m/2⌉}` per target.
- **Beating rho at arity m** requires per-target cost `B^{m/2−1}`, i.e. a factor B below the
  k-SUM bound — "every proposal must say where that factor comes from" (barrier map §3).
- **The algebraic-solver escape** (barrier map §3): F4/F5 with degree falls is the one family
  the k-SUM bound does not obviously apply to; its cost is `≈ (#columns)^ω` with
  `#columns = Σ_{k≤D} C(N,k)`. The k-SUM bound `2^{N/2}` forces the entropy floor
  `D/N ≳ 0.035` (ω = 2.37) or `≳ 0.07` (ω = 2). The measured D line (`D = 3 → 6` over
  `N = 2 → 22`) has slope ≈ **0.14**, *above* the floor — "nothing measured contradicts
  k-SUM" (barrier map §3). The under-rho condition at 256 bits, m = 3 is `D ≤ 10`; the
  registered conjecture `d_F = 4 + ⌊(t−2)/4⌋` would give `D ≈ 36` at `t = 130`, cost
  `≈ 2^330`, "dead" (barrier map §3).
- **The roots-of-unity family as measured** `[measured]`: ENC-0.2 arms run 29–94× rho at
  w = 0 for priced 20–24-bit arms (`mythos-run-rho/LEADS.md` §A5); no IC arm has a fitted
  cost exponent below rho's (`docs/status/IC_STATUS_REPORT_20261031.md` §3.2, cited there).

---

## 3. The μ_B tower's saving at 256 bits

The μ_B tower's contribution is **applicability**: it makes the roots-of-unity factor-base
family runnable at primes like secp256k1 where `p − 1` has no divisor near `N^{1/m}`. On the
**cost axis** its saving over the best alternative is what the algebraic-solver escape is
worth — and that is what §2's floor and slope decide:

- At a 256-bit prime with `B ≈ p^{1/3} = 2^{85.3}` and m = 3, the k-SUM bound gives
  `B^{3/2} = p^{1/2} ≈ 2^{128}` per target — the same order as rho at that size
  `[derived]`. The family is *at* rho under k-SUM, not below it.
- To go below rho the tower's F4 must come in under k-SUM, i.e. keep `D/N` under the slope floor
  (≈ 0.035–0.07, barrier map §3). The measured D line has slope ≈ 0.14, *above* the floor
  — "nothing measured contradicts k-SUM" (barrier map §3) — and the registered conjecture
  `d_F = 4 + ⌊(t−2)/4⌋` gives `D ≈ 36` at `t = 130`, cost `≈ 2^330`, "dead" (barrier map
  §3). Under either the measured slope or the conjecture, the tower does **not** come in under rho
  at 256 bits; the under-rho condition there is `D ≤ 10` (barrier map §3).

So the tower's cost-axis saving at 256 bits is **zero or negative**: the family stays at
≈ rho (k-SUM), and the conjectured D growth makes it worse. The tower's real contribution
is the applicability it restores — which TRANCHE-A already stated: "it changes
applicability, not cost."

---

## 4. The μ_B build cost at 256 bits

Two known constructions of E′ with `B | #E′(F_p)`, `B ≈ p^{1/3}`:

1. **Random search** `[derived]`: ≈ B trials, each a curve-order computation
   (SEA, poly(log p)). At 256 bits: `≈ 2^{85.3}` orderings, i.e. `≈ 2^{85}` field-level
   operations. That build cost alone exceeds the ECCp-131 rho-parity budget `2^{64.92}` by
   a factor `≈ 2^{20}`, and is itself `≈ 2^{43}`× cheaper than a full 256-bit rho solve
   (`≈ 2^{128}`) — but it is build cost *alone*, before any relation collection, solving
   or descent, and the family it feeds is at ≈ rho under k-SUM (§3), so the build buys no
   net saving.
2. **CM shortcut** `[measured/derived, TRANCHE-A §A2]`: find `t ≡ p+1 (mod B)`,
   `|t| ≤ 2√p`, `4p − t² = D f²` with D squarefree and small. The density of candidates
   whose `4p − t²` has squarefree part ≤ 10^6 is `≈ 10^6 / 2^{129} ≈ 2^{-109}`; over the
   `≈ 4p^{1/3} = 2^{87.3}` candidates in the Hasse interval the expected number of hits is
   `≈ 2^{87.3 − 109.6} = 2^{-22.3} ≪ 1`. **The CM method almost surely finds nothing at
   256 bits** — it is not a feasible construction there, only at toy sizes (where TRANCHE-A
   found D = 7, 43, 59 among 19–40 candidate k).

So at 256 bits the build is either `≈ 2^{85}` orderings (random search) or unavailable
(CM). There is no third known route.

---

## 5. Verdict

`build ≥ tower saving` at 256 bits:

- build `≈ 2^{85}` (random search) or unavailable (CM);
- tower cost-axis saving `≈ 0` (the family is at ≈ rho under k-SUM; the algebraic-solver
  escape does not fire at the measured slope or the conjecture).

**A2 closes negative as a cost lead** `[derived]`: the μ_B splitter tower does not pay for
its construction at the sizes that matter. It **retains its applicability value** — the
splitter construction is measured (TRANCHE-A §A2) and removes the `p − 1` obstruction for
the roots-of-unity family at primes where that family is already competitive — but at 256
bits the family is at ≈ rho under k-SUM, so the tower cannot be the sub-rho IC arm the
program is looking for.

**Honest scope** `[derived]`:

- The negative is about **256-bit scaling**, not toy correctness. At toy sizes
  (`p ~ 2^13–2^17`) the build is a handful of trials and the tower runs; the D measurement
  the lead asks for ("measure D on the same cell as the roots-of-unity arm") is still open
  at toy size but cannot change the 256-bit verdict, since the build cost dominates.
- The verdict uses the **measured D slope (0.14)** and the **registered conjecture
  d_F**; if a future measurement lowers the slope under the entropy floor (0.035–0.07),
  the algebraic-solver escape could reopen the cost question — but the build cost
  (`≈ 2^{85}`) would still have to be charged, and it already exceeds the rho-parity
  budget `2^{64.92}` on its own.
- This note does not touch Conjecture A′ (straight-line-program complexity), which is
  recorded open in the B1 note (crypto#8052 §8).

---

## 6. Ledger effect

- `mythos-run-rho/LEADS.md` §Tier A A2: status updated to "splitting true; build priced;
  closes negative as a cost lead at 256 bits; applicability retained."
- `mythos-run-rho/GOALS.md` G2.3: `done` — build cost priced into the model; `build ≥
  tower saving` holds; A2 closed negative as a cost lead. G2 (its parent) closes negative
  for the cost axis, with the applicability result retained.
- No change to the rho-parity picture (B1 note, crypto#8052) or to the G3 discriminator
  (owned by another session).

No PCC claim is minted; this is scoped desk cost-pricing over recorded numbers.