# L06 scope: non-pair (2,2,2) and odd-ℓ (ℓ,ℓ,ℓ) kernels for prime-order genus-3 Jacobians

**Date.** 2026-12-02. **Kind.** desk scope; no run, no repository change. **Worktree.**
`/Volumes/SSD990/llm/tmp/opencode/summation-polynomial-alternatives-20261130` (sparse checkout of
`isogeny-labs/crypto`). **Standing.** Every number quoted from the repository is `[pcc:unchecked]`.
Tags below separate **established** (a derivation in the record, checked by an assessor), **measured**
(a count or computation in the record, not a theorem), **proposed** (a plan or conjecture), and
**missing** (no implementation or no record).

**Answer in one paragraph.** The L06 gate as frozen is an *existence* gate for odd-ℓ rational
`(ℓ,ℓ,ℓ)` kernels, not a codomain gate: H1 says a non-negligible share of prime-order genus-3
hyperelliptic Jacobians have `χ mod ℓ = h h*` with `gcd(h,h*) = 1`, and the adopted kill line is
1%; the L06 run was voided by an ambiguity gate that failed at 3.75% against a 2% limit, and the F2
re-freeze passed every pilot gate but has no decision data. The separate `(2,2,2)` question left by L06 — whether the 30 affine-type (non-pair)
Lagrangians give a non-hyperelliptic codomain — has since been answered *at the level of type*:
over ℂ, 0 of 48 affine codomains have a vanishing even theta-null; over `F_p` at p = 17..47, 803 of
1556 affine codomains are plane-quartic Jacobians over `F_p`, 753 are quadratic twists, 44 are
degenerate, and 606/800 = 75.8% of prime-order curves have at least one Jacobian codomain. What
remains missing on both halves is the *explicit construction*: no affine `(2,2,2)` isogeny on points
is known, and the odd-ℓ route has a published algorithm (Tian, J. Cryptology 2021) but no
implementation in the repository. The smallest useful cells are p = 17, ℓ = 2 (affine kernel,
`F_{17^7}`) for the non-pair curve, and p = 29, ℓ = 3, k = 13 (`F_{29^13}`) for a strict L06
`(3,3,3)` cell; p = 31, ℓ = 3, k = 4 (`F_{31^4}`) is a cheaper but non-L06 smoke test. Both are
desk-plus-local-CPU feasible; neither yields a transfer until a map on divisors and a plane-quartic
index calculus exist.

---

## 1. The gate as recorded

### 1.1 L06, 2026-11-16: hypothesis, pass condition, verdict

The frozen protocol is `research/g2plus_leads_20261116/L06_odd_ell_isogeny_census/PROTOCOL.md`
(hashes in `frozen.sha256`). Section 1 states the hypothesis verbatim:

> "H1. For odd `l in {3, 5, 7}`, a non-negligible share of genus-3 hyperelliptic Jacobians `J`
> over `F_p` with `#J(F_p)` prime have `chi mod l = h h^*` with `deg h = 3` and
> `gcd(h, h^*) = 1`. By DERIVATION.md section 1, each such curve has an `F_p`-rational Lagrangian
> `ker h(pi)` in `J[l]`, the kernel of an `F_p`-rational `(l,l,l)`-isogeny."
> — `PROTOCOL.md:10-13`

> "Main-session kill criterion (adopted unchanged): H1 is killed if fewer than 1% of prime-order
> curves fire, for every `l in {3, 5, 7}`."
> — `PROTOCOL.md:15-16`

The pass condition is the decision rule of section 6, applied only after all gates G0–G7 pass:

> "1. Any of G0-G7 failed: **void (instrument)**. 2. `n < 300`: **inconclusive (sample)**.
> 3. `F_l < 0.01` for every `l in {3, 5, 7}`: **killed**. 4. `lo_l >= 0.01` for at least one
> `l in {3, 5, 7}`: **supported**. 5. Otherwise: **inconclusive**."
> — `PROTOCOL.md:131-135`

So the gate is: **all of G0–G7 pass, at least 300 pooled PRIME curves, and the Wilson lower bound
of the fire rate is at least 1% for at least one odd ℓ.** "Supported" means only that rational
odd-ℓ Lagrangians exist at the measured rate; the protocol says explicitly:

> "What H1 does not claim: that the isogeny is computable at useful cost, or that its codomain is
> a plane-quartic Jacobian. The codomain is not computed (DERIVATION.md section 6)."
> — `PROTOCOL.md:18-20`

**What happened.** G1 (the two independent `χ` methods must agree, with at most 2% ambiguous
draws) failed: 9 of 240 gate draws were ambiguous, 3.75%, against the 2% limit
(`L06_odd_ell_isogeny_census/RESULTS.md:11`). The frozen rule therefore returns **void
(instrument)**, not "killed" and not "supported" (`RESULTS.md:32-36`). The measured pooled PRIME
rates were `F_3 = 167/600 = 27.8%`, `F_5 = 161/600 = 26.8%`, `F_7 = 144/600 = 24.0%`, all far above
the 1% kill line (`RESULTS.md:53-63`), but these are **counts, not protocol results**.

The independent assessor's judgement is important and is recorded:

> "My own judgement, which does not change the verdict: the G1 failure looks like a badly
> calibrated gate, not a broken instrument. All 231 draws with a unique chi agree with exact
> enumeration (0 disagreements). The ambiguous draws are curves with a large rational 2-torsion.
> … Such draws cannot have prime order."
> — `L06_odd_ell_isogeny_census/ASSESSMENT_RERUN.md:17-25`

The assessor also recomputed all 600 PRIME fire flags independently with 0 mismatches
(`ASSESSMENT_RERUN.md:64-69`). So **H1 itself was neither refuted nor supported**: the instrument
gate failed, the mathematics survived the audit, and the verdict is void by the protocol's own
rule. The L06 record is explicit that the codomain and the isogeny were never computed
(`ASSESSMENT_RERUN.md:122-146`; `DERIVATION.md:190-217`).

### 1.2 F2, 2026-11-17: the re-frozen gate that is actually pending

The re-freeze is `research/g2plus_followups_20261117/F2_L06_refreeze_rerun/PROTOCOL.md`. It keeps
H1 verbatim ("H1 (unchanged from L06)", `PROTOCOL.md:73-78`), keeps the 1% kill line
(`PROTOCOL.md:80-81`), and replaces the rate gate G1 with an exact-resolution gate and ten
correctness gates G0–G10 (`PROTOCOL.md:166-213`). The decision rule is the same five-step rule
with G0–G10 (`PROTOCOL.md:215-223`). It also says explicitly what "supported" would not mean:

> "**What it would not mean.** The isogeny is not computed. Its codomain is not computed and could
> be a hyperelliptic Jacobian, a plane-quartic Jacobian, or a decomposable or non-Jacobian
> principally polarised abelian threefold. Descent of a codomain curve to `F_p` is not examined.
> The cost of evaluating the isogeny is not measured."
> — `F2_L06_refreeze_rerun/PROTOCOL.md:83-93`

The pilot (`F2_L06_refreeze_rerun/PILOT.md`) ran every gate at the decision sizes and reported
`gate_failures: []`: G1 auto 200/200 agree at p = 257, G1 B 40/40, G1 C 20/20, G8 error 0 and
unresolved 0 at every p, G9 87,253 streams with 0 overlaps, G10 51,638 L06 curves regenerated with
0 collisions (`PILOT.md:38-54`). The pilot's own words: "Every census run stopped at
`prime_target` (120 PRIME at each p)" (`PILOT.md:56`). But there is **no decision run and no
RESULTS.md** in the F2 directory. So the F2 gate is *re-frozen and pilot-passed, decision run
pending*.

### 1.3 The two ACTIVE items and the 2026-12-02 lead

`docs/ACTIVE.md` carries two unchecked items from 2026-11-20:

> "- [ ] Genus 3, (2,2,2) non-pair kernels: decide by explicit small-p computation whether the 30
> non-pair (affine-type) Lagrangians of a prime-order hyperelliptic genus-3 Jacobian give a
> non-hyperelliptic codomain, the open question left by g2plus L06 (Claude, 2026-11-20, PR #4693)"
> — `docs/ACTIVE.md:993`

> "- [ ] Genus 3, odd l: re-freeze and finish the L06 (l,l,l) kernel census, then prototype one
> (3,3,3) isogeny to a plane quartic on a toy prime-order curve and price it against 2LP and rho
> (Claude, 2026-11-20, PR #4693)"
> — `docs/ACTIVE.md:994`

The 2026-12-02 lead list repeats the framing:

> "| 5 | **Non-pair (2,2,2) / odd-ℓ (ℓ,ℓ,ℓ) kernels for prime-order genus-3** (transfers #6) | the
> only remaining way to reopen Smith/Tian for prime-order genus-3 Jacobians | re-freeze the L06
> gate; compute one non-pair isogeny codomain | desk + medium compute | no construction yet; the
> L06 gate must be re-frozen |"
> — `research/next_leads_20261202/README.md:17`

The thesaurus itself is now locatable at
`/Volumes/SSD990-2/workspace/docs/ic-thesaurus/transfers-covers.md` (also in
`/Volumes/SSD990-2/workspace-fresh/...` and the other workspace checkouts). Its §B6 row is:

> "| 6 | Non-pair (2,2,2) Lagrangians / odd-ℓ (ℓ,ℓ,ℓ) kernels (L06) | Only remaining way to reopen
> Smith/Tian for prime-order genus-3 Jacobians | Re-freeze L06 gate; compute one non-pair isogeny
> codomain | Medium | research/g2plus_leads_20261116/README.md |"
> — `transfers-covers.md:349`

The two thesaurus entries that carry the lead's two halves are more specific. The Smith-admissibility entry says:

> "**Status:** CLOSED for pair-type kernels on prime order (2026-11-15); re-OPENED in principle for
> non-pair (2,2,2) Lagrangians, 1583/1583 odd-order curves have two (research/g2plus_leads_20261116/README.md,
> "L06, l = 2", 2026-11-16).
> **Next discriminating action:** as recorded: "Whether the non-pair isogeny is computable is open"
> (g2plus_leads README); (proposed) compute one non-pair (2,2,2) isogeny codomain at a toy prime and
> test whether it is a Jacobian."
> — `transfers-covers.md:136-137`

The Tian entry says:

> "**Definition:** Tian (J. Cryptology 2023) maps `Res_{F_{q^3}/F_q} E` by an F_q-rational
> (ℓ,ℓ,ℓ)-isogeny onto a plane-quartic Jacobian, enabling Diem IC on cubic-extension curves without
> a GHS cover; L06 tests the existence of rational (ℓ,ℓ,ℓ) kernels on genus-3 Jacobians.
> … **Status:** OPEN-NEXT-STEP (L06 needs re-freeze) … **Next discriminating action:** as recorded:
> re-freeze L06 with the ambiguity gate measured at the census primes; then decide on a
> theta-coordinate (ℓ,ℓ,ℓ) implementation."
> — `transfers-covers.md:142-146`

**A correction to the thesaurus entry.** The Tian definition conflates two different papers and two
different sources. The 2023 paper (arXiv:2012.07173, J. Cryptology 36) is the `E/F_{q^3}`
Weil-restriction cover attack; it starts from `Res_{F_{q^3}/F_q} E`, not from a genus-3 hyperelliptic
Jacobian. The algorithm for `(ℓ,ℓ,ℓ)`-isogenies *from genus-3 hyperelliptic Jacobians to
non-hyperelliptic Jacobians* is the 2021 paper (arXiv:2007.03172, J. Cryptology 2021). L06's
`(ℓ,ℓ,ℓ)` kernels are of the second kind. The thesaurus entry should cite the 2021 paper for the
L06 construction and keep the 2023 paper as the separate cubic-extension route. The rest of the
entry (L06 needs a re-freeze) is accurate.

The "no construction yet" in the lead's blocker column is accurate for the explicit construction,
but it is **stale for the codomain-type question**, as the next subsection shows.

### 1.4 What the later records already settle, and what they do not

Two records after the lead close the *type* half of the `(2,2,2)` question:

- `research/g3_transfer_gates_20261120/` (lead #3, 2026-11-20). Over ℂ, on three random
  hyperelliptic genus-3 curves, **0 of 48 affine-type codomains** (16 per curve) and **0 of all
  135 kernels on one curve** (512 codomains with repetition) have a vanishing even theta-null; a
  positive control finds vanishing ones where expected. The record's verdict: "**Numerically (over
  C): generically a plane-quartic Jacobian**" (`RESULTS.md:14`), and the literature gate is
  "**open**" for affine type (`RESULTS.md:14`, `LITERATURE.md:32-50`).
- `research/g3_affine_twist_20261121/` (2026-11-21). Over `F_p`, p = 17..47, 800 prime-order
  curves, both Frobenius-stable affine kernels: **803 Jacobians of curves over `F_p`, 753
  quadratic twists, 44 degenerate (`χ_18 = 0`)**; Jacobian share `r = 803/1556 = 0.516 [0.491,
  0.541]`; **606/800 = 0.758 [0.727, 0.786]** of curves have at least one affine kernel whose
  codomain is a plane-quartic Jacobian over `F_p` (`RESULTS.md:14-21`). The two kernels of one
  curve behave independently (`RESULTS.md:111-113`).

The underlying affine statement is older than either study: L06's A2 arm measured it on
**1,583/1,583 ODD curves** (`fire_2 = 1583`, `pair-type = 0`, `stable_other = 2`;
`ASSESSMENT_RERUN.md:104-106`), and `g3_transfer_gates` re-confirmed it on 1,200/1,200 prime-order
curves. The "1583/1583" in the thesaurus is the L06 number; the 1,200/1,200 is the re-confirmation.

So the question "is the affine codomain a plane quartic or hyperelliptic?" is **measured, not
open**, in the generic case and at small p: it is generically a plane quartic, with a per-codomain
twist coin-flip and a 2.75% degenerate (hyperelliptic) rate. What is still open is the **explicit
construction**:

> "**The isogeny itself.** This study decides the twist **without constructing the codomain curve
> or the map**. Still missing: an algorithm for the affine-type `(2,2,2)`-isogeny `J -> Jac(X)` on
> points (kernel over `F_{p^7}`; Milio's theta method gives no explicit map to non-hyperelliptic
> quotients); a model of `X` over `F_p` …; evaluation of divisor images."
> — `g3_affine_twist_20261121/RESULTS.md:138-148`

The odd-ℓ half has a different status: the construction is *published*, not missing in the
literature, but missing in the repository. Tian's 2021 paper is an algorithm for exactly this
object; see §2.3 and §4.3.

**The lead should therefore be re-scoped.** "Compute one non-pair isogeny codomain" is no longer a
question about *which* variety the codomain is; it is a question about *whether the isogeny and the
curve can be written down and evaluated*. The phrase "the only remaining way to reopen Smith/Tian"
is also too strong for the `(2,2,2)` half: reopening Smith for prime order needs an affine
construction that does not exist, and even then the transfer needs a map on divisors and a
plane-quartic index calculus, neither of which exists in the repository.

---

## 2. The mathematical object

### 2.1 Setting

Let `p` be an odd prime, `H: y^2 = f(x)` a squarefree genus-3 hyperelliptic curve with `deg f = 7`
(one point at infinity), `J = Jac(H)`, `π` the `p`-power Frobenius, and

```
χ(T) = T^6 - s1 T^5 + s2 T^4 - s3 T^3 + p s2 T^2 - p^2 s1 T + p^3,
#J(F_p) = χ(1),  #J^tw(F_p) = χ(-1).
```

For a prime `ℓ ≠ p`, `V = J[ℓ]` is a 6-dimensional `F_ℓ`-space with the Weil pairing `e` of the
principal polarisation; `e(πx, πy) = e(x,y)^p`. A **Lagrangian** is a 3-dimensional subspace `L`
with `e|_L = 1` (maximal isotropic). It is **Frobenius-stable** if `π(L) = L`; then `L` is the
kernel of an `F_p`-rational isogeny `J → J/L` of degree `ℓ^3`, written `(ℓ,ℓ,ℓ)`.

### 2.2 The `(2,2,2)` case: 135 Lagrangians, 105 pair + 30 affine

For `ℓ = 2`, `J[2]` is the space of even subsets of the 8 Weierstrass points `Ω` modulo
`{∅, Ω}`, with pairing `|A ∩ B| mod 2` (`DERIVATION.md:134-146`). There are **135** maximal
isotropic subspaces:

- **105 pair type.** From a partition of `Ω` into four disjoint pairs
  (`8!/(2^4 4!) = 105`). The kernel is spanned by the four differences `P_i - Q_i`; disjointness
  makes it 2-Weil isotropic. These are the kernels of **Smith's trigonal construction**
  (Recillas/Donagi–Livné): the quotient is the Jacobian of a plane quartic, and the construction
  is explicit when the pair partition is Frobenius-stable.
- **30 affine type (non-pair).** From the `F_2^3` structures on the 8 points
  (`8!/|AGL_3(F_2)| = 40320/1344 = 30`). The 14 affine planes, with `∅` and `Ω`, form `RM(1,3)`,
  the `[8,4]` extended Hamming code; its image mod `Ω` is a 3-dimensional isotropic subspace. In
  these Lagrangians **every nonzero element has weight 4**; there is no weight-2 difference of two
  Weierstrass points. They are the "non-pair" or "affine-type" kernels.

The counts 135/105/30 are checked by gate G6 in L06 (`RESULTS.md:16`) and by the explicit table in
`src/cryptanalysis/smith_kernel_coverage.rs::lagrangians()`, which returns each Lagrangian as
seven nonzero 4-subsets plus a pair/affine flag (`src/cryptanalysis/smith_kernel_coverage.rs:329-390`).
The quotient `J/L` is a principally polarised abelian threefold. For pair type, Smith's
construction gives the codomain curve and the isogeny; for affine type, **no explicit construction
is known** (`DERIVATION.md:163-175`, `g3_transfer_gates_20261120/LITERATURE.md:81`).

### 2.3 The odd-ℓ `(ℓ,ℓ,ℓ)` case

For odd `ℓ`, a rational `(ℓ,ℓ,ℓ)` kernel is a 3-dimensional `F_ℓ`-subspace `V ⊂ J[ℓ]` with
`e|_V = 1` and `π(V) = V`; `|V| = ℓ^3`. The L06 criterion produces one from a factorisation of
`χ mod ℓ`:

> "For monic `h` of degree `d` with `h(0)` a unit mod `l`, define
> `h^*(T) = T^d h(p/T) / h(0)` … 'Criterion fires at `l`': there is a monic cubic `h` over `F_l`
> with `chi = h h^* (mod l)` and `gcd(h, h^*) = 1`."
> — `DERIVATION.md:20-26`

Then `V = ker h(π)` is a rational Lagrangian: `V = V_h ⊕ V_{h*}`, `dim V_h = 3`, and
`h*(π)` is invertible on `V_h`, which forces `e(V_h, V_h) = 1` (`DERIVATION.md:28-56`). The kernel
points live over `F_{p^k}`, where `k` is the multiplicative order of `T` in `F_ℓ[T]/(h)`; for
prime-order `J`, `k > 1` always (`DERIVATION.md:58-61`, `SPEC.md` `ext_deg`).

The criterion is **sufficient, not necessary**. If `χ mod ℓ` is squarefree and has a self-reciprocal
factor, no rational Lagrangian exists at all (Claim B, `DERIVATION.md:84-103`). If `χ mod ℓ` is
not squarefree, the criterion is silent: the `undetermined` class can still contain rational
Lagrangians (e.g. a self-dual factor of multiplicity 2). The L06 census reports the three classes
`fire / none / undetermined` and never claims completeness (`PROTOCOL.md:30-31`).

There is **no pair/affine dichotomy for odd ℓ**: Smith's trigonal construction is a 2-torsion
construction, and there is no Weierstrass-point partition description of `J[3]`, `J[5]`, `J[7]`.
Every rational odd-ℓ Lagrangian is "non-pair" in the sense that Smith's construction does not apply.
What does apply is **Tian's algorithm** (see §4.3): it takes an arbitrary maximal isotropic `V` as
input (Remark 4.1 of arXiv:2007.03172) and computes the quotient and the codomain curve, assuming
the quotient is non-hyperelliptic (the generic case).

### 2.4 Why prime order blocks the pair (Smith) route but not odd ℓ

For the odd-degree model, `#J` odd iff `f` is irreducible iff Frobenius acts on the 8 Weierstrass
points as a 7-cycle on the finite points plus a fixed point at infinity (`DERIVATION.md:132-149`).
A Frobenius-stable pair partition would have to pair infinity with a fixed point; there is none. So
**no rational pair-type kernel exists** when `#J` is prime. The census confirms it: `k = 1`
(irreducible `f`) passes Smith 0 of 1,110 curves (`research/smith_near_prime_20261114/RESULTS.md:34,45`),
and in the even-degree model 0 of 168 prime-order curves passes (`research/smith_even_census_20261115/RESULTS.md:1-20`).
The even-degree type `(8)` does admit a pairing, but its rational 2-rank is 1, so `#J` is always
even; prime order has type `(1,7)` or `(3,5)`, neither of which has a stable pairing.

Prime order does **not** block the odd-ℓ route: the L06 criterion is a statement about `χ mod ℓ`,
and `#J` prime only says `χ(1) ≠ 0 mod ℓ`, i.e. `1` is not a root of `χ mod ℓ`. Nothing forbids
`χ mod ℓ = h h*` with `gcd(h,h*) = 1` (`DERIVATION.md:58-61`). The kernel points are not
`F_p`-rational individually, but the subgroup is. That is the whole point of the lead.

### 2.5 Construction versus transfer/IC use

These are different milestones and the record sometimes conflates them.

- **Construction.** Produce the codomain ppav, preferably an explicit curve `X/F_p`, and the
  isogeny `φ: J → J'` (at least on a generating set, ideally on divisors). This is a
  geometry/algebra task.
- **Transfer/IC use.** Map a DLP instance `Q = [m]P` on `J` to `φ(P), φ(Q)` on `J'`, solve the DLP
  there with an index calculus that wins against rho, and pull `m` back. This needs (i) the curve, (ii) the
  map on divisors, (iii) a **plane-quartic index calculus** (Diem's `Õ(q)`), and (iv) a measured
  cost below matched rho.

The repository has no plane-quartic index calculus:

> "No index calculus on a plane quartic (Diem's) is implemented. Until one is, a transfer row
> measures what the route costs today. It does not show the route is cheaper."
> — `docs/ecbench/README.md:1386-1388`

The L06 census measures neither construction nor transfer: it counts kernels. A positive census
would say only "rational odd-ℓ kernels exist on prime-order Jacobians at rate X"
(`DERIVATION.md:216-217`). The `(2,2,2)` study `g3_affine_twist_20261121` likewise decides the
twist "without constructing the codomain curve or the map" (`RESULTS.md:140-148`). The
`hec_breakthrough_search_20261120/REPORT.md` puts the priority sharply: the destination
measurement (Diem IC on generic prime-order plane quartics) is "the logical prerequisite for every
hyperelliptic→quartic transfer"; "Nothing downstream is worth building until it is shown that the
quartic destination actually wins against q^{4/3} at reachable p under honest pricing"
(`research/hec_breakthrough_search_20261120/REPORT.md:48`).

Two measured comparators make the gap concrete, both `[pcc:unchecked]`:

- The **pair-type Smith route**, which *has* the explicit isogeny, is recorded as "C route (Ψ +
  Diem 2LP) / IC on H = **0.500 [0.447, 0.572] at p=8209** on FPM mid; C route / rho on H 0.60–0.83
  from p=1031 … fitted exponents 0.90 vs 1.27" (`research/smith_transfer_cost_20261115/RESULTS.md`,
  quoted in `transfers-covers.md:126`). This is a **modest win** at the tested sizes (lower is
  better: 0.50× the cost of IC on H at p = 8209, 0.60–0.83× the cost of rho from p = 1031), with
  the rho intervals reaching or crossing 1 at every prime. It is the benchmark a non-pair
  construction would have to match, not a failure.
- The **Tian route** at q = 8191 is recorded as "Diem IC / rho … **0.001 / 3.89 / 15.5** across the
  three native-price readings (medians 0.007/27/109) — below rho only at native price 0"
  (`research/tian_n3_quartic_route_20261024/REPORT.md`, quoted in `transfers-covers.md:144`). At the
  more honest native prices (0.1 and 1) it is 3.89× and 15.5× rho. This is the caution: the
  published Tian route is not a win at its tested size except under the most favourable accounting.

The pair-type comparator says a working construction can be priced; the Tian comparator says the
accounting and the destination measurement dominate the verdict. Neither says the L06 cells will
win. This is why the note's go/no-go separates the construction cell from the transfer claim.

---

## 3. The smallest computable instance

### 3.1 Non-pair `(2,2,2)`: p = 17, ℓ = 2

**Instance (measured, already in the repository).**

```
p = 17
H: y^2 = x^7 + 14x^6 + 5x^5 + x^4 + 15x^3 + 6x^2 + 6x + 10
   (coefficients constant→leading: [10, 6, 6, 15, 1, 5, 14, 1])
#J(F_17) = 4817 (prime)
f irreducible (odd #J), so Frobenius is a 7-cycle plus infinity
affine kernel L = 0, nonzero elements the seven 4-subsets
  [0,1,2,4], [0,1,3,6], [0,1,5,7], [0,2,3,7], [0,2,5,6], [0,3,4,5], [0,4,6,7]
kernel points over F_{17^7} (k = 7)
codomain type: Jacobian of a plane quartic over F_17 (χ_18 sign +1)
```

Source: `research/g3_affine_twist_20261121/data/main.jsonl`, row with `p=17`,
`f=[10,6,6,15,1,5,14,1]`, `L=0`. The two evaluations are `t=12` with `c=1`, `val=2` and `t=13`
with `c=11`, `val=3`; both products `leg(c)·leg(val)` are `+1` at p = 17, and `kappa_p = +1` at
p = 17 in the positive-control table (`RESULTS.md:60-70`). The curve has `N1 = 17`,
`P = [4913, -289, 153, 31, 9, -1, 1]` (constant→leading), i.e. `χ(T) = T^6 - T^5 + 9T^4 + 31T^3 +
153T^2 - 289T + 4913`.

**Why this is the smallest calibrated instance.** The `g3_affine_twist` protocol runs p = 17, 19,
29, 31, 37, 41, 43, 47 (`PROTOCOL.md:76-80`); p = 13 appears only in the development script
(`dev/devtest.py`, D2 of `RESULTS.md:171-177`). The absolute floor p = 3 or 5 is not excluded —
there may well be a prime-order genus-3 Jacobian with an affine kernel there — but no record
screens it, and the positive control (Smith pair type) is calibrated only at the protocol primes.
So "smallest computable" means **smallest instance with a calibrated type decision and a concrete
kernel label**, which is p = 17.

**What is already known.** The codomain is a plane-quartic Jacobian over `F_17`, by the
Lachaud–Ritzenthaler–Zykin/Meagher criterion (`χ_18` a square), with the positive control fixing
the constant (`g3_affine_twist_20261121/PROTOCOL.md:16-25`, `LITERATURE.md:9-14`). This is a
**type** result, not a curve: the study does not construct `X` or the isogeny
(`RESULTS.md:138-148`).

**What is missing.** The explicit plane quartic `X/F_17` and, a fortiori, the affine `(2,2,2)`
isogeny on points. The kernel is known as a set of seven 4-subsets; the theta-product formulas and
the finite-field tower exist in `g3_affine_twist_20261121` (Python); the assembly into a curve is
not implemented.

### 3.2 Odd-ℓ `(3,3,3)`: p = 29, ℓ = 3, k = 13 (strict L06)

**Instance (measured, already in the repository).**

```
p = 29
H: y^2 = x^7 + 4x^6 + 10x^5 + 11x^4 + x^3 + 11x^2 + x + 17
   (coefficients constant→leading: [17, 1, 11, 1, 11, 10, 4, 1])
#J(F_29) = 30577 (prime)
χ mod 3 = Pbar = T^6 + T^5 + 2T^4 + 2T^3 + T^2 + T + 2  ("2112211")
h = T^3 + T^2 + 2  ("2011")
h* = T^3 + 2T + 1 ("1201")
h h* = Pbar, gcd(h,h*) = 1, deg h = 3
k = 13, kernel points over F_{29^13} (about 2^63.2)
```

Source: `research/g3_transfer_gates_20261120/census_out.jsonl`, row with `p=29`,
`f=[17,1,11,1,11,10,4,1]`, `l["3"] = {Pbar:"2112211", h:{"2011":1, "1201":1}, kmin:13,
squarefree:true}`; `nJ=30577`, `N=[37,815,24391]`, `P=[24389,5887,319,-37,11,7,1]`. The dual
computation follows `census.py::dual` (`census.py:370-377`). This is a **strict L06 firing case**:
`χ mod 3` is squarefree, `h h* = χ mod 3`, `gcd(h,h*) = 1`, so `ker h(π)` is a rational
`(3,3,3)` kernel by `DERIVATION.md:28-56`.

**Why p = 29 is the smallest measured strict instance.** The `g3_transfer_gates` census uses
p ∈ {29, 31, 37, 41, 43, 47} (`PROTOCOL.md:1-10`); p = 29 is the smallest prime in that set, and
it has 30 curves with a strict squarefree `k = 13` kernel. p = 31 has 10, p = 37 has 12, etc.
(`census_out.jsonl`). The absolute floor p = 7 (≡ 1 mod 3) or p = 13/19 is not screened. The field
`F_{29^13}` is about 2^63, so the kernel field is a 64-bit field: entirely feasible for a one-off.

**The cheaper non-L06 smoke test.** p = 31, `f=[19,22,25,0,11,11,0,1]`, `#J = 29569` (prime),
`χ mod 3 = (T+1)^2(T^2+1)^2` (`Pbar="1201021"`), `h = (T+1)(T^2+1) = T^3+T^2+T+1`, `k = 4`,
kernel points over `F_{31^4}` (about 2^20). Source: same `census_out.jsonl` row p = 31,
`f=[19,22,25,0,11,11,0,1]`, `l["3"] = {Pbar:"1201021", h:{"101":1,"11":1}, kmin:4}`. Here `h` is
self-reciprocal (`h* = h`), so `gcd(h,h*) ≠ 1`; this is **not** an L06 coprime-split case. It is
a legitimate rational Lagrangian by the self-dual-multiplicity-2 block argument
(`g3_transfer_gates_20261120/PROTOCOL.md:100-105`), but it tests the isogeny machinery, not the
L06 criterion. Use it as the cheap `(3,3,3)` smoke test, not as the L06 cell.

### 3.3 What is out of reach for a first cell

- **p = 257+ L06 decision curves.** The F2 decision census is for *existence*, not a codomain; its
  `ext_deg` at ℓ = 3 is 13 or 26, at ℓ = 5 up to 124, at ℓ = 7 up to 342
  (`g3_transfer_gates_20261120/RESULTS.md:91-103`). A `(7,7,7)` kernel over `F_{p^{342}}` is not a
  local-CPU first cell.
- **Cryptographic p.** The kernel field degrees grow with the root orders; nothing in the record
  measures a `(3,3,3)` isogeny at cryptographic size, and the missing implementation is the
  bottleneck, not the field size alone.
- **Even-degree models.** Prime order in the even model has type `(1,7)` (2 affine kernels) or
  `(3,5)` (none); the `(8)` type has a stable pairing but even `#J`. The odd-degree p = 17
  instance is the clean one.

---

## 4. Tool/command, or the missing implementation

### 4.1 Inventory

| Component | What it does | Bearing on this cell | Status |
|---|---|---|---|
| `isogeny_algos/` (`README.md`, `src/theta.rs`, `src/theta_g.rs`) | Genus-1 and genus-2 isogenies; general-dimension `(2,...,2)` theta chains in level-2 coordinates (`theta_g.rs`), starting from products of elliptic curves or with explicit order-8 data `t8` | Level-2 theta machinery is the right family for `(2,2,2)`, but there is **no genus-3 Jacobian theta null, no Thomae, and no odd-ℓ theta**; `theta_g` is exercised at g = 2 and g = 4 from product/Kani starts, not from a hyperelliptic genus-3 Jacobian | Implemented, not applicable off the shelf |
| `src/cryptanalysis/smith_kernel_coverage.rs` | Enumerates the 135 `J[2]` Lagrangians, pair vs affine, `χ mod 2`, stability under a cycle type; `lagrangians()` returns the seven 4-subsets | Gives the affine kernel labels for the p = 17 instance | Implemented (Rust) |
| `src/cryptanalysis/smith_prop24.rs`, `smith_trigonal.rs` | Smith's Propositions 2/4 and the explicit trigonal correspondence `R` for **pair type** | Template for a codomain construction, but pair type only; cannot be pointed at the affine kernel | Implemented (Rust) |
| `src/bin/smith_walk_dlp.rs` | Pair-type Smith walk to a plane quartic; `modeltest`, `canon`, `build_quartic` fit a quartic through canonical image points (`build_quartic` at `src/bin/smith_walk_dlp.rs:309-345`) | The quartic fitter and `PlaneQuartic` verification are reusable; the point source is Smith's trigonal map, not the affine theta isogeny | Implemented (Rust), pair type |
| `src/cryptanalysis/plane_quartic_pic.rs` | Plane-quartic Picard arithmetic, smoothness certificate, point counting helper | Verifies a produced codomain (smoothness, `#Jac(C)(F_p)`) | Implemented (Rust) |
| `research/g3_affine_twist_20261121/` (`thetalib.py`, `derive.py`, `fpeval.py`, `formulas/f_*.json`) | Derives the 18 `θ_B` product formulas from Thomae + duplication; evaluates `χ_18(J/L)` over `F_{p^28}`; the main arm ran at p = 17..47 | The only existing instrument that touches the affine codomain over a finite field; computes the **type**, not the curve; explicitly leaves the "square-root issue" and the curve model open (`RESULTS.md:138-148`) | Research code (Python), not a CLI |
| `research/g3_transfer_gates_20261120/theta_arm.py` | Numerical theta nulls / period matrix over ℂ; all 135 kernels; the 0/48 affine-vanishing result | Reference geometry for the codomain type; not a finite-field constructor | Research code (Python) |
| `src/bin/tian_quartic_smoothness.rs` | Proves smoothness of Tian's two published rational plane quartics, `F257` (arXiv:2007.03172) and `F523` (arXiv:2012.07173), 15 coefficients in `x4,x3y,...,z4` order | Output-format and sanity-check fixture for a Tian implementation, not an isogeny | Implemented (Rust), fixtures only |
| `research/g2plus_leads_20261116/L06_odd_ell_isogeny_census/l06/`, `.../F2_L06_refreeze_rerun/l06r/` | `χ`, order search, criterion, GS reference; no isogeny, no theta, no codomain | The gate instrument; not the construction | Implemented (Rust), existence only |
| Magma | — | Not installed (`which magma` empty) | Absent |
| SageMath 10.9, PARI/GP | General algebra; no built-in genus-3 `(2,2,2)` or `(ℓ,ℓ,ℓ)` isogeny | Could be used for independent checks, but the repository rule is no Python for research computation; Sage is not a substitute for the missing algorithm | Available, not a tool for this cell |

The honest summary: **there is no command that computes a non-pair `(2,2,2)` codomain or an odd-ℓ
`(ℓ,ℓ,ℓ)` codomain.** The first cell is an implementation task.

### 4.2 What the non-pair p = 17 cell requires

The existing `g3_affine_twist` instrument gives the 18 products
`θ_B[c1] θ_B[c2]` for pairs of even characteristics, as polynomials in 28 fourth roots of
branch-point differences, evaluated over `F_{p^28}` (`RESULTS.md:25-52`). The missing steps to a
curve are:

1. **Curve and kernel.** Fix the p = 17 row above; the affine kernel `L=0` is the seven 4-subsets
   in `data/main.jsonl`. Move the odd model to an even model by `u = 1/(x-t)` (the instrument
   already does this; `PROTOCOL.md:44-48`).
2. **Theta products.** Evaluate the 18 formulas individually (not only their product `S_L`) over
   the tower `F_{17^7} ⊂ F_{17^14} ⊂ F_{17^28}`; the code and the formula JSONs exist. Gate: each
   value lands in `F_17` for the Frobenius-stable `L` (the existing G1).
3. **Theta nulls / curve.** Recover the 8 level-2 theta nulls from the products up to the
   square-root/sign choices, then assemble the Coble/Aronhold quartic (Tian arXiv:2007.03172
   §4.1 gives the Aronhold system from 64 theta values; Milio, Math. Comp. 2020, gives the same
   reconstruction). The `g3_affine_twist` record calls this the "square-root issue" and leaves it
   open (`RESULTS.md:145-148`). A bounded search over the sign/scale choices, filtered by
   smoothness and the Frobenius charpoly, is the natural first implementation.
4. **Descent and verification.** The `χ_18` sign is already `+1` at p = 17, so the curve should
   descend to `F_17` (not the twist). Verify with `plane_quartic_pic::smoothness_certificate` and
   `#Jac(C)(F_17) = 4817` (or the correct L-polynomial); the `build_quartic` fitter is a fallback
   if the theta assembly gives points rather than coefficients.
5. **Map.** Not available: the affine `(2,2,2)` isogeny on points is exactly what Milio's method
   does not give for non-hyperelliptic quotients (`g3_transfer_gates_20261120/LITERATURE.md:24`;
   `g3_affine_twist_20261121/RESULTS.md:142-144`). The first cell can produce the curve but not a
   transfer.

**Proposed command (does not exist):**

```
cargo run --release --bin g3_codomain -- \
  --p 17 --f 10,6,6,15,1,5,14,1 --kernel 0 --ell 2 \
  --out research/<new>/p17_affine_L0.json
```

The output should be the 15 quartic coefficients, the smoothness certificate, the Frobenius
charpoly and the point count. No such binary is in the tree.

### 4.3 What the odd-ℓ p = 29 cell requires

Tian's algorithm (arXiv:2007.03172, J. Cryptology 2021) is the published route. Its input is a
maximal isotropic `V ⊆ J[ℓ]`; Remark 4.1 says a basis of the ℓ-torsion can be computed by
Couveignes' method and the rational maximal isotropic subgroups enumerated. The steps, from the
paper's §3–§4:

1. **Torsion basis.** Compute a symplectic basis of `J[3]` over `F_{29^13}` (Couveignes; or
   division-polynomial/Cantor arithmetic plus random points and cofactor multiplication), and the
   maximal isotropic `V = ker h(π)` with `h = T^3+T^2+2`. Verify `|V| = 27`, `e|_V = 1`,
   `π(V) = V`. The field is 63 bits; this is the main new code.
2. **Weil functions / theta.** Compute normalized Weil functions `f_P` for `P ∈ J[3]` at level 3,
   the descent theta `θ̃ = Σ_{P∈V} f̃_P`, and the 2-torsion values `β_S g_S(S_δ)` of `A = J/V`
   (Tian §4.1, eq. (4.1)–(4.2)). The paper's formulas are explicit; the implementation is the
   work.
3. **Aronhold quartic.** Use Tian eq. (4.3) (or Milio's reconstruction) to get the plane quartic
   from the 64 theta values; the `tian_quartic_smoothness` fixtures give the output format and a
   sanity check.
4. **Descent and verification.** The quotient is a priori over `F_{29}`; the paper says
   "generically isomorphic (over `F_{q^2}`)" to a Jacobian, so the Serre twist must be checked
   (the `χ_18`-style criterion, or a direct comparison of the Frobenius charpolys). Verify
   smoothness, `#Jac(C)(F_29) = 30577` (or the twist), and the isogeny degree 27 on a test divisor.
5. **Map.** Tian's §4.2 lifts a Kummer point to `J_D` and gives "an explicit expression for the
   `(ℓ,ℓ,ℓ)`-isogeny" (intro, after §4.1). This is the advantage of the odd-ℓ route: the map is in
   the paper, unlike the affine `(2,2,2)` case.

**Why the p = 31, k = 4 case is the cheap smoke test.** `h = T^3+T^2+T+1` is self-reciprocal, so
the kernel is not an L06 coprime-split case; but the field is `F_{31^4}` (20 bits), the
3-torsion is easy, and the same code path exercises Tian's algorithm. Do this before p = 29, k = 13.

**Proposed command (does not exist):**

```
cargo run --release --bin g3_ell_isogeny -- \
  --p 31 --f 19,22,25,0,11,11,0,1 --ell 3 --h 1,1,1,1 \
  --out research/<new>/p31_ell3_k4.json
```

(`--h` coefficients low→high; p = 29 would be `--h 2,1,1,0` for `T^3+T^2+2`.) No such binary is
in the tree.

---

## 5. Go/no-go for a desk-plus-local-CPU first cell

### 5.1 GO: the p = 17 non-pair codomain curve (primary)

**Why go.** The codomain type is already decided (`χ_18 = +1`, Jacobian over `F_17`), the curve and
kernel are concrete, the theta-product formulas and the finite-field tower already exist, and the
missing piece is a bounded assembly/sign-resolution step. It is the cheapest way to turn the
`(2,2,2)` half from "type measured" into "one explicit non-pair codomain curve".

**Success criterion.** A smooth plane quartic `C/F_17` with `#Jac(C)(F_17) = 4817` (or the
correct quadratic twist, if the descent check says so), Frobenius charpoly matching the codomain
ppav, and the 15 coefficients reproducible from the p = 17 row. The curve need not come with the
isogeny map.

**Kill criterion.** After the bounded sign/scale search (2^7 sign patterns × the natural scales),
no smooth quartic with the correct order and charpoly; or the theta products vanish for the chosen
kernel (then try the other affine kernel `L=1`, or another p = 17 row; the type data has 100
curves at p = 17). If both kernels on 3 curves fail, stop and report the assembly obstruction —
that would be a real negative about the theta-product route, not about the geometry.

**Budget.** 1–3 days of Rust (or Sage-free) coding; under 1 CPU-hour at p = 17. The existing Python
instrument does one codomain in 0.24–0.39 s (`data/main.jsonl` `sec` fields), so the arithmetic is
not the cost; the assembly is.

### 5.2 GO, conditional: the odd-ℓ cells (p = 31 k = 4, then p = 29 k = 13)

**Why go.** The strict L06 instance at p = 29, ℓ = 3, k = 13 has a 63-bit kernel field; Tian's
algorithm is published with explicit formulas and gives the map. If it works, it is the first
end-to-end `(ℓ,ℓ,ℓ)` construction on a prime-order genus-3 Jacobian and the first strict L06 cell
with a curve. The p = 31 k = 4 case is the cheap smoke test for the same code (20-bit field,
non-L06 kernel).

**Success criterion.** For p = 31, k = 4: a smooth plane quartic over `F_31` (or `F_{31^2}`) with
the correct Frobenius charpoly and a checked degree-27 isogeny on a test divisor. For p = 29,
k = 13: the same for a strict L06 kernel, with the `h = T^3+T^2+2` kernel and `#J = 30577`.

**Kill criterion.** The quotient is hyperelliptic for every tried kernel/curve (detected by a
vanishing even theta constant or a failed Aronhold reconstruction), or the 3-torsion basis over
`F_{29^13}` is not computable within the budget. If p = 31 k = 4 works but p = 29 k = 13 does not,
the obstruction is the torsion-field degree, which is itself a useful measurement.

**Budget.** 1–2 weeks of implementation; minutes of CPU per instance. The Lubicz–Robert complexity
is `Õ(ℓ^{rg/2})` with `r = 4` for ℓ = 3 (3 is not a sum of two squares), i.e. `Õ(3^6) = Õ(729)`
field operations for the theta step, negligible next to the torsion basis.

### 5.3 NO-GO: pricing against 2LP and rho, and any cryptographic-p claim

**No pricing yet.** The non-pair route has no map on divisors; the odd-ℓ route has a map only on
paper; and the repository has no plane-quartic index calculus (`docs/ecbench/README.md:1386-1388`).
A "price against 2LP and rho" at this stage would be a paper model, not a measurement, and the
`hec_breakthrough_search` report is explicit that the destination measurement is the prerequisite
for every hyperelliptic→quartic transfer (`REPORT.md:48`). The existing comparators show why the
accounting matters: pair-type Smith is 0.50× IC on H at p = 8209 and 0.60–0.83× rho from p = 1031
(a modest win, intervals reaching 1), while Tian at q = 8191 is below rho only at native price 0
and 3.89× / 15.5× rho at native prices 0.1 / 1 (`transfers-covers.md:126,144`).

**No cryptographic-p claim.** The L06 census at p = 257..4099 is an existence census; the F2
decision run is not done; the smallest `(3,3,3)` candidate instances are p = 31, k = 4 and p = 29,
k = 13, and none of them has been constructed. The ext_deg at ℓ = 7 reaches 342
(`g3_transfer_gates_20261120/RESULTS.md:98`), and nothing in the record evaluates a
cryptographic-size isogeny. Any claim that the exponent 4/3 → 1 is "reopened" is unsupported.

### 5.4 Recommended order and the parallel census

1. **F2 decision census (parallel, cheap).** The re-freeze is written and the pilot passed all ten
   gates; the pilot's five decision-size census runs took 21, 40, 75, 82 and 183 s
   (`PILOT.md:23-28`), about 7 CPU-minutes in total, and the protocol budgets under 10 CPU-minutes
   per prime (`PROTOCOL.md:187`). Run it to settle the existence gate. It does not construct
   anything, but it removes the "void" label and gives the rate a protocol result.
2. **p = 17 non-pair curve (primary construction cell).** As in §5.1.
3. **p = 31, ℓ = 3, k = 4 (isogeny smoke test).** As in §5.2; non-L06, cheap.
4. **p = 29, ℓ = 3, k = 13 (strict L06 cell).** As in §5.2; the real odd-ℓ milestone.
5. **Only then** consider a pricing model, and only after the destination IC measurement
   (`hec_breakthrough_search_20261120/REPORT.md` rank #1) exists.

The first cell is therefore **GO for the p = 17 non-pair curve**, with the F2 census as a cheap
parallel; the odd-ℓ cells are **GO conditional** on the p = 17/31 pipeline; the transfer/pricing
claims are **NO-GO** until a map and a plane-quartic IC exist.

---

## 6. Status ledger

| Claim | Status | Where |
|---|---|---|
| `J[2]` has 135 maximal isotropic subspaces, 105 pair + 30 affine; 30 = `8!/|AGL_3(F_2)|`; affine = all nonzero elements weight 4, `RM(1,3)` | **Proved** (module computation, gate G6) | `L06_odd_ell_isogeny_census/DERIVATION.md:151-161`; `RESULTS.md:16`; `src/cryptanalysis/smith_kernel_coverage.rs:329-390` |
| For odd `#J` (odd-degree model), exactly two affine-type Lagrangians are `F_p`-stable, kernel points over `F_{p^7}` | **Proved** (7-cycle argument) + measured 1,200/1,200 | `DERIVATION.md:132-149`; `g3_transfer_gates_20261120/RESULTS.md:14`; `smith_kernel_coverage.rs` |
| Prime order blocks Smith's pair route: 0/1,110 odd-degree `k=1`; 0/168 prime-order even-degree | **Measured** (with a proof of the 7-cycle obstruction) | `smith_near_prime_20261114/RESULTS.md:34,45`; `smith_even_census_20261115/RESULTS.md:1-20` |
| L06 criterion: `χ mod ℓ = h h*`, `gcd(h,h*)=1` ⇒ `ker h(π)` is a rational Lagrangian | **Proved** | `DERIVATION.md:28-56` |
| L06 criterion is sufficient, not necessary; squarefree self-reciprocal factor ⇒ no rational Lagrangian (Claim B) | **Proved** | `DERIVATION.md:63-103` |
| L06 rates 27.8/26.8/24.0% at ℓ=3/5/7 | **Measured, void as a protocol result** (G1 failed 3.75% vs 2%) | `L06_odd_ell_isogeny_census/RESULTS.md:11,32-36,53-63`; `ASSESSMENT_RERUN.md:8-25` |
| F2 re-freeze: all ten gates pass on the pilot | **Measured (pilot)**; no decision run | `F2_L06_refreeze_rerun/PILOT.md:38-54`; `PROTOCOL.md:166-223` |
| Affine `(2,2,2)` codomain is generically a plane-quartic Jacobian, not hyperelliptic/decomposable | **Measured over ℂ** (0/48 affine, 0/135 on one curve, positive control) | `g3_transfer_gates_20261120/RESULTS.md:14,120-150` |
| Over `F_p`, p=17..47: 803/1556 affine codomains are Jacobians, 753 twists, 44 degenerate; 606/800 = 75.8% of curves have ≥1 Jacobian codomain | **Measured**, small p only | `g3_affine_twist_20261121/RESULTS.md:14-21,82-113` |
| The p=17 row is a Jacobian over `F_17` (`χ_18` square) | **Measured** (criterion calibrated by Smith positive control) | `g3_affine_twist_20261121/data/main.jsonl`; `RESULTS.md:54-80` |
| The p=29, ℓ=3, k=13 row is a strict L06 kernel (`h=T^3+T^2+2`, `h h* = Pbar`, `gcd=1`) | **Measured** (charpoly/module classification) | `g3_transfer_gates_20261120/census_out.jsonl`; `PROTOCOL.md:95-118` |
| Explicit affine `(2,2,2)` isogeny / codomain curve | **Missing** | `g3_affine_twist_20261121/RESULTS.md:138-148`; `g3_transfer_gates_20261120/LITERATURE.md:81` |
| Explicit odd-ℓ `(ℓ,ℓ,ℓ)` isogeny / codomain curve in the repository | **Missing**; Tian 2021 gives the algorithm | `research/g2plus_leads_20261116/.../DERIVATION.md:190-217`; arXiv:2007.03172 §4 |
| Tian 2021 algorithm takes arbitrary maximal isotropic `V` and computes the quotient + curve + map (assuming non-hyperelliptic quotient) | **Literature** (read at abstract/intro/§4.1 level; not independently checked in-repo) | arXiv:2007.03172; J. Cryptology 2021 |
| Tian 2023 (arXiv:2012.07173) is the `E/F_{q^3}` Weil-restriction cover attack, not the genus-3-hyperelliptic `(ℓ,ℓ,ℓ)` algorithm | **Literature** (distinct paper) | arXiv:2012.07173; survey S31, `SURVEY.md:416` |
| Plane-quartic index calculus (Diem) implemented | **Missing** | `docs/ecbench/README.md:1386-1388` |
| Pair-type Smith C-route: 0.50× IC on H at p=8209, 0.60–0.83× rho from p=1031; fitted exponents 0.90 vs 1.27 | **Measured** `[pcc:unchecked]` | `research/smith_transfer_cost_20261115/RESULTS.md`, quoted in `transfers-covers.md:126` |
| Tian route at q=8191: Diem IC/rho 0.001 / 3.89 / 15.5 at native prices 0 / 0.1 / 1; below rho only at native price 0 | **Measured** `[pcc:unchecked]` | `research/tian_n3_quartic_route_20261024/REPORT.md`, quoted in `transfers-covers.md:144` |
| Transfer/pricing at cryptographic p | **Not supported** | `hec_breakthrough_search_20261120/REPORT.md:48`; this note §5.3 |

---

## 7. Sources (paths cited)

**L06 / F2 gate**
- `research/g2plus_leads_20261116/L06_odd_ell_isogeny_census/PROTOCOL.md` (H1 §1; G1 §5; decision rule §6)
- `.../L06_odd_ell_isogeny_census/DERIVATION.md` (§1 rational Lagrangian; §2 Claim A/B; §4 ℓ=2 and 135/105/30; §6 codomain requirements)
- `.../L06_odd_ell_isogeny_census/RESULTS.md` (G1 false; verdict void; rates)
- `.../L06_odd_ell_isogeny_census/ASSESSMENT_RERUN.md` (verdict; independent recomputation; what blocks transfer)
- `research/g2plus_followups_20261117/F2_L06_refreeze_rerun/PROTOCOL.md`, `PILOT.md` (re-freeze; all gates pass; no decision data)
- `research/g2plus_leads_20261116/README.md` (L06 row; "needs a re-freeze, not new mathematics")
- `docs/ACTIVE.md:993-994` (the two open items)
- `research/next_leads_20261202/README.md:17` (the 2026-12-02 lead)
- `/Volumes/SSD990-2/workspace/docs/ic-thesaurus/transfers-covers.md` (the thesaurus; §B6 row at
  line 349; Smith-admissibility entry at 131-138; Tian entry at 140-146; Smith C-route cost at 126;
  Tian-route cost at 144). The same file exists in `workspace-fresh`, `workspace-setec-credentials`,
  `workspace-prime-ic` and `.tmp/ws-prime-ic` under `/Volumes/SSD990-2/`.

**Smith / prime order**
- `research/smith_near_prime_20261114/RESULTS.md` (0/1,110 at `k=1`)
- `research/smith_even_census_20261115/RESULTS.md` (0/168 prime-order even models; type (8) even)
- `src/cryptanalysis/smith_kernel_coverage.rs` (`lagrangians()`; 135/105/30)
- `src/cryptanalysis/smith_prop24.rs`, `src/cryptanalysis/smith_trigonal.rs`, `src/bin/smith_walk_dlp.rs` (pair-type construction; `build_quartic`)

**Affine `(2,2,2)` codomain**
- `research/g3_transfer_gates_20261120/RESULTS.md` (0/48 over ℂ; exactly 2 affine kernels; kernel over `F_{p^7}`)
- `.../g3_transfer_gates_20261120/LITERATURE.md` (Smith pair type; Milio; no affine construction; Tian 2007.03172)
- `.../g3_transfer_gates_20261120/PROTOCOL.md` (block guarantees; `k<=4` predictions)
- `.../g3_transfer_gates_20261120/census_out.jsonl` (p=29 strict k=13; p=31 k=4)
- `research/g3_affine_twist_20261121/RESULTS.md` (803/1556 Jacobian; 606/800 coverage; degenerate; what remains)
- `.../g3_affine_twist_20261121/PROTOCOL.md` (LRZ/Meagher criterion; population)
- `.../g3_affine_twist_20261121/LITERATURE.md` (LRZ, Meagher, Ritzenthaler; no affine construction)
- `.../g3_affine_twist_20261121/data/main.jsonl` (p=17 row)
- `.../g3_affine_twist_20261121/thetalib.py`, `derive.py`, `fpeval.py`, `formulas/` (theta products; `χ_18`)

**Odd-ℓ construction**
- S. Tian, "Translating the discrete logarithm problem on Jacobians of genus 3 hyperelliptic curves with `(ℓ,ℓ,ℓ)`-isogenies", arXiv:2007.03172, J. Cryptology 2021, doi 10.1007/s00145-021-09401-3 (algorithm; §4.1 Aronhold; §4.2 map; Remark 4.1 arbitrary `V`)
- S. Tian, "Cover attacks for elliptic curves with prime order", arXiv:2012.07173, J. Cryptology 36 (2023), doi 10.1007/s00145-023-09474-2 (the `E/F_{q^3}` Weil-restriction cover attack; the survey's S31)
- `research/summation_polynomial_alternatives_20261130/SURVEY.md:109,259,416` (the survey's Tian row; S31)
- `src/bin/tian_quartic_smoothness.rs` (Tian's published quartic fixtures F257/F523; 15-coefficient format)

**Tooling / transfer caveat**
- `isogeny_algos/README.md`, `isogeny_algos/src/theta.rs`, `isogeny_algos/src/theta_g.rs` (genus-2 and general `(2,...,2)` theta; no genus-3 Jacobian null)
- `src/cryptanalysis/plane_quartic_pic.rs` (quartic verification/arithmetic)
- `docs/ecbench/README.md:1381-1388` (no plane-quartic IC; transfer row measures cost, not a win)
- `research/smith_transfer_cost_20261115/RESULTS.md` (pair-type Smith C-route cost)
- `research/tian_n3_quartic_route_20261024/REPORT.md` (Tian route cost at q=8191)
- `research/hec_breakthrough_search_20261120/REPORT.md:26-50,71-85` (destination-first priority; affine codomain summary; L06/F2 status)
- `research/summation_polynomial_alternatives_20261130/notes/slot_theta_kummer.md` (level-2 theta needs rational 2-torsion; background only, not a codomain tool)
