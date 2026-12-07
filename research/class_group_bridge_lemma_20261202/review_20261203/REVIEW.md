# Independent review of THEORY.md (class-group / CM bridge simulation lemma)

Lead: `LEAD-STR-class-group-ecdlp-bridge` / `H-CLGP-63f471`. Reviewed file:
`research/class_group_bridge_lemma_20261202/THEORY.md` (and README.md where
it restates THEORY.md). Date 2026-12-03.

Role: **per-draft verifier** of the `prove-verify-rounds` skill. I am not
the author and did not edit the draft. Every step and citation was treated as
wrong until checked. Under the skill's rules, a model verifier's acceptance
is **not** a lab result. Everything below stays **[pcc:unverified]** until an
Otto verifier, a Lean proof or an independent replay accepts it. The base
theorem (Thm 15.1 of `crypto:RESEARCH_ISOGENY_FIBERS_ECDLP.md`) is still
unverified, and THEORY.md inherits that.

Inputs: THEORY.md, README.md, the first red-team review
(`research/structure_leads_chase_20261202/chase_and_review.json`, key
`class-group-bridge`), `workspace:docs/ic-thesaurus/structure-generic.md`
("CM / class-group bridges", exit criterion "write and review the simulation
lemma … If it holds, close the bridge"), and the literature listed in §6.

## 1. Verdict per item

| item | verdict | one-line reason |
|:--|:--|:--|
| Fact 1 (t² − 4q ≡ (q−1)² mod r) | HOLDS | Direct computation. Under H3, r ∤ D_π = [O:Z[π]]²·D_O, so r ∤ D_O and r is prime to every conductor, and r splits. |
| Fact 2 (eigen-character e: O → F_r, kernel 𝔯 = (r, π−1)) | HOLDS | End(E) is commutative and contains π, so it preserves the eigenvalue-1 line. e(ᾱ) = (u+vq)/2 is also right. |
| Lemma B (transport = known scalar) | HOLDS-WITH-FIX | Correct for **invertible** 𝔞 (prime to the conductor f). Fix F1. |
| Lemma S (simulation, Shoup bound) | HOLDS-WITH-FIX | The argument is right. The constant is stated loosely and inconsistently. Fixes F2 and F3. |
| Cor. S1 (any-degree model, overhead 1) | HOLDS | Each TR call is one rational isogeny; each HECKE_pt call is ≤ ℓ+1. |
| Cor. S2 (small-degree model) | HOLDS-WITH-FIX (relabel) | The query counts are right. The "small-degree" label is wrong, and the corollary is not needed for the lower bound. Fix F4. |
| Lemma C (pointed action = DLP) | HOLDS-WITH-FIX | It agrees with Arpin–Castryck–Komada Eriksen–Lorenzon–Vercauteren Thm 3.2 and Prop. 1. The hypothesis O^* = {±1} is unnecessary, and j = 0/1728 need the unit-quotient form. Fixes F5–F8. Exact toy check: 9/9 instances pass (§4). |
| Lemma D(a) (P ↦ E/⟨P⟩ is constant on G \ {0}) | HOLDS | ⟨P⟩ = G_E for every P ≠ O, since G_E has prime order. |
| Lemma D(b) (homomorphisms G → Cl(O) are trivial) | HOLDS-WITH-FIX | H7 (r > h(O)) is stronger than needed. r ∤ h(O) suffices. Fix F9. |
| Lemma D(c) | n/a | A declared non-claim; it is correct that it is not covered. |
| Lemma E(a) (generic bilinear target) | HOLDS | Target handles carry polynomials of degree ≤ 2, with ≤ 2/r per pair. The total is ≤ (M+2)(M+1)/r + 1/r ≤ (M+2)²/r + 1/r. |
| Lemma E(b) (CM self-pairings need r ∣ disc) | HOLDS-WITH-FIX | The necessary condition m ∣ Δ_O is confirmed from the CRYPTO 2023 abstract. The second clause, "μ_{r^k} ⊂ F_q", is not supported by what I could read and should be dropped. Fix F10. |
| §0 / README "An oracle leaks x **iff** it sees Γ₁(r)-level data" | FAILS | Lemma D(a) and D(c) contradict it. Restate as F11. |
| §7 list ("Heegner-type … closed" and "lifts to char 0 … not closed") | FAILS (internally inconsistent) | Heegner points are characteristic-0 objects. Fix F12. |
| README verdict "KILLED" | FAILS | The lemma is generic-model only, and the lead's own definition includes non-generic mechanisms. The correct outcome is NARROWED (§3). |

No fatal mathematical error was found. Every fix below is local, and none of
them changes the exponent-1/2 conclusion inside the model.

## 2. Exact fixes

**F1 (Lemma B, scope of 𝔞).** Replace "an ideal 𝔞 ⊂ O" with "an invertible
ideal 𝔞 ⊂ O (equivalently, for the action, one prime to the conductor f)".
Both Silverman III.4.11 and the class-order statement 𝔞^k = (α) need 𝔞
invertible. Add: "𝔯 ∣ 𝔞 iff E[𝔞] ⊇ G_E". This is already in the proof and
is correct.

**F2 (Lemma S, constant).** The proof gives exactly

  Pr[A outputs x] ≤ (C(M+2, 2) + 1)/r = ((M+2)(M+1)/2 + 1)/r.

Use this form in §0, in Lemma S and in README.md. Currently §0 says
(M+2)²/r + 1/r and Lemma S says (M+2)²/(2r) + 1/r. Both are valid upper
bounds, but they are different statements. Say explicitly that the Lean
plan's `revealed_card_le` counts ordered pairs and so certifies only the
weaker (M+2)(M+1)/r + 1/r. That is enough for Ω(√r), but it is not the
stated constant. Checked: the union bound over C(M+2, 2) unordered
distinct-polynomial pairs per curve, each of degree ≤ 1, adds up correctly.
Per-curve tables only reduce the pair count. SAMPLE constants and the
simulator's hidden generators g_E are independent of x, so the argument
stands.

**F3 (Lemma S, units of M).** State that M counts *handles*: every
negation, and every unit twist chosen per handle under H5, is one handle.
Any comparison with √(πr/4) for rho with the negation map must convert
units. Lemma S claims only the exponent, so this is not a correctness
issue. (This agrees with the first review.)

**F4 (Cor. S2).** (a) Rename the unconditional bullet "reduced-ideal model".
Its isogenies have degree up to √(|D|/3) ≈ 1.15·√q, about 2^128 for a
256-bit q. That is not small, and §16.3 of the parent note prices one such
evaluation above rho. (b) Say that the GRH bullet's smoothing step (writing a
given class as a product of O(log|D|) small primes) is done by the unbounded
simulator and is **not priced**. Classically it is subexponential. (c) Add:
"S2 is not needed for the lower bound. Lemma S already treats TR as one
linear map, and a lower bound in the any-degree model (S1) implies one in any
model with fewer oracles. S2 only matters if one wants to *realise* TR with
small-degree calls, and then it states a call count, not a cost." (d) The
reduced representative 𝔞' must be prime to f to factor into invertible
primes in a non-maximal order. Choose a representative of norm prime to f·r.
It still has norm O(√|D|) up to a factor that changes no exponent; state this
instead of quoting √(|D|/3) for every order.

**F5 (Lemma C, drop O^* = {±1}; units for j = 0/1728).** Restate as follows.
Assume H1, H3, H4 and r ≥ 5. Then:

* (O/𝔯)^* = F_r^*, and the unit map O^* → F_r^*, u ↦ e(u), is injective.
  For r ≥ 5 none of 1−(−1), 1−i, 1−ζ₃ lies in 𝔯, because their norms are
  4, 2 and 3, and 1−ζ₆ is a unit. So |O^*| ∣ r − 1, and the toy check
  confirms this.
* Exact sequence (ACELV Prop. 1 with Λ = {1}, 𝔪 = 𝔯):
  1 → O^* → (O/𝔯)^* → Cl_𝔯(O) → Cl(O) → 1, with left map u ↦ e(u).
* K = ker(Cl_𝔯(O) → Cl(O)) ≅ F_r^*/e(O^*), of order (r−1)/|O^*|. It acts on
  the fibre over E, which is (G_E \ {0})/Aut(E), by scaling through
  (d) ↦ [d].
* |Cl_𝔯(O)| = |X_1(O)| = h(O)·(r−1)/|O^*|. The value is
  h(O)(r−1)/2 except for O = Z[i] (divide by 4) and O = Z[ζ₃] (divide by 6).
  The second case is **the secp256k1 crater** (j = 0, h = 1), so this fix
  matters for the lab's main target.
* (iii) "Up to a sign" becomes "up to a unit". DLP from PVEC takes 1 PVEC
  call, a principal-generator extraction (β with (β) equal to the returned
  class; polynomial time by lattice reduction or Cornacchia, unpriced in the
  GGM; the first review flagged this too), and at most |O^*| ≤ 6 equality
  tests d·g = Q over d ∈ e(β)·e(O^*).

**F6 (Lemma C, direct freeness proof).** Replace "transitive with equal size
means free" (correct, but it depends on the count) with the direct argument,
which needs no count. Suppose [𝔞]*(E, P) ≅ (E, P). Then 𝔞 = (β) is
principal, and β·P = u(P) for some u ∈ Aut(E) = O^*. So e(βu^{-1}) = 1,
hence (β) = (βu^{-1}) with βu^{-1} ≡ 1 mod 𝔯, which is trivial in Cl_𝔯(O).
This is the argument of ACELV Thm 3.2.

**F7 (Lemma C, the ideal group).** Ray classes mod 𝔯 use invertible ideals
prime to 𝔯. "Prime to r·f" is a valid choice of representatives but is
stronger than needed: ideals divisible by 𝔯̄ but not 𝔯 still map G onto G.
State Cl_𝔯(O) = I_O(𝔯)/P_{O,1}(𝔯) as in ACELV.

**F8 (Lemma C, citation; replaces self-critique item 3).** Cite: ACELV
(arXiv 2407.14450, Thm 3.1 and Thm 3.2, Prop. 1, and the worked example
"take Λ = {1} and let f be a prime number such that fO = 𝔪·𝔪̄ … the ray
class group I_O(𝔪)/P_{O,1}(𝔪) acts freely and transitively on … O-oriented
elliptic curves … equipped with an eigenvector of σ acting on E[f]". With
𝔪 = (f, √−p − 1) this is "a distinguished F_p-rational point of order f (up
to negation)"). ACELV attribute the ray-class observation to
Galbraith–Perrin–Voloch, "CSIDH with level structure", ePrint 2023/1726,
Prop. 2.5. For C(iii), cite ACELV's closing remark: vectorization with level
structure reduces to Cl_O vectorization "potentially at the cost of a
discrete logarithm computation" ([GPV23, Alg. 2]). Lemma C(iii) is that
remark, made exact (equivalence) in our setting. Lemma C is therefore **not
new**. Present it as a restatement of ACELV/GPV specialised to 𝔪 = (r, π−1)
with G = E(F_q)[r]. Also note the identification of "up to F_q-isomorphism"
with ACELV's "up to K-oriented isomorphism". It holds once the orientation
is normalised by ι(π) = Frobenius, because an F_q-isomorphism commutes with
Frobenius.

**F9 (Lemma D(b)).** Replace H7 with "r ∤ h(O)". A homomorphism from a group
of prime order r into a finite abelian group of order h is trivial iff
r ∤ h. H7 implies this, but it is not required.

**F10 (Lemma E(b)).** Replace the from-memory criterion with what the
CRYPTO 2023 paper states in its abstract (Castryck, Houben, Merz, Mula, van
Buuren, Vercauteren, "Weak instances of class group action based
cryptography via self-pairings", ePrint 2023/549): "the order m of such a
self-pairing [non-trivial, cyclic domain, compatible with isogenies between
O-oriented curves] necessarily satisfies m ∣ Δ_O (and even 2m ∣ Δ_O if
4 ∣ Δ_O …) and is not a multiple of the field characteristic". Conversely,
such pairings exist for every m meeting these conditions. Under H3,
Fact 1 gives r ∤ Δ_O for every O ⊇ Z[π], so **no isogeny-compatible
self-pairing of order r exists on G**. Drop "μ_{r^k} ⊂ F_q": it is not a
necessary condition in the abstract, and the full PDF was not readable (§6).
Rewrite the clause "the only gain is MOV" as: "a concrete bilinear map that
is *not* isogeny-compatible and is non-degenerate on G×G moves the DLP into
μ_r ⊂ F_{q^e}^*. That is MOV/Frey–Rück, priced by e. With e large it is out
of reach. With e = 1 (H3 fails) the lemma does not apply." Also add the
CRYPTO 2020 genus-theory paper (Castryck, Sotáková, Vercauteren, ePrint
2020/151). Its assigned characters χ: Cl(O) → {±1} are functions of the two
*curves* (E, E′). That makes them label-layer oracles, so Lemma S makes them
free and they carry no information on x. The same paper is the reason the
lemma must keep label oracles free and unbounded, since such characters
really are computable.

**F11 (README "Exact obstruction").** Replace the "iff" with what is proved:
"(1) An oracle with no point input, or one that takes points but acts as
fixed known homomorphisms (H5), leaks nothing (Lemma S). (2) Pointed
vectorization at Γ₁(r) level is equivalent to the DLP up to a unit
(Lemma C). (3) Point-dependent maps outside H5 can leak partial information
(Lemma D(c)) and are not classified." The README also says
K ≅ F_r^*/{±1}; change it to F_r^*/e(O^*) (F5).

**F12 (§7 consistency).** In the "closed" list, replace "Pointed /
X_1-level / Heegner-type CM point actions" with "pointed / X_1(r)-level
actions on F_q-curves (the reductions of Γ₁(r) CM points)". Move "Heegner
points and other characteristic-0 CM points used as more than their
F_q-reductions" to the "not closed" list, together with the char-0/Q_p
lifts.

## 3. Corrected scope statement

**Closed in the model** (isogeny-augmented generic group model of Thm 15.1,
with lazily created curves of the whole F_q-isogeny class; [pcc:unverified],
model-verifier review only). Let an algorithm have all of the following:
free, unbounded label oracles (Cl(O) action, vectorization including
subexponential class-group computation, roots of H_O and CM labels, Hecke
neighbours at X_0 level, End and eigenvalue tables, genus characters);
point-level transports along φ_𝔞 and its inverse; Hecke maps on points and
diamond operators; and sampling, all acting as fixed known homomorphisms
(H5). Such an algorithm succeeds with probability at most
((M+2)(M+1)/2 + 1)/r after M handles. So it needs Ω(√r) handles, and the
exponent 1/2 is unchanged. Pointed (Γ₁(r), X_1(O)) vectorization adds
nothing new, because it *is* the ECDLP up to a unit (Lemma C, as in
ACELV/GPV). An isogeny-compatible self-pairing of order r does not exist when
e ≥ 2 (Lemma E(b) via the CRYPTO 2023 criterion). A generic bilinear target
keeps the bound (E(a)). A concrete one reduces to MOV.

**Not closed. These stay open and should be linked, not reassigned without
ids.** The lead ids below were found by grep in this checkout; their current
atlas statuses were not checked.

1. Representation-level uses of CM structure (coordinates, factor bases,
   summation polynomials, quotient coordinates; §15.4 rows 4–6). Candidate
   homes: `LEAD-STR-special-j-ic-semaev`,
   `LEAD-STR-small-cm-disc-nonunit-endo`,
   `LEAD-STR-class-representative-ic-selection`.
2. Characteristic-0 and Q_p lifts: Heegner/CM points as global objects,
   canonical lifts, xedni-type lifts, anomalous p-adic lifts. Candidate
   homes: `LEAD-TRF-cm-canonical-lift-heights`,
   `LEAD-ICP-char0-lifting-xedni-smoothness`,
   `LEAD-TRF-anomalous-padic-lift`.
3. GHS-weak members of the isogeny class over composite extension fields.
   Candidate homes: `LEAD-TRF-ghs-binary-composite`,
   `LEAD-STR-isogeny-walk-weak-neighbour`.
4. Point-dependent oracles outside H5 (Lemma D(c)), for example a
   normalisation chosen per point from its coordinates. This belongs with
   item 1.
5. Embedding degree e = 1 (r ∣ q − 1), where H3 fails. This is already MOV
   with e = 1, so it is not a live residual for deployed curves.

## 4. Exact toy check of Lemma C (native Rust, deterministic) [pcc:unverified]

`check/` (Cargo, no dependencies, rustc 1.97.0). Run with
`cargo run --release`; it writes `check_output.jsonl`. There is no
randomness. The instances come from a fixed first-hit search: special
D_π ∈ {−12, −16, −36, −75, −147} with p ∈ [100, 700), and 4 fundamental D_π
with h ≥ 5 and p ∈ [300, 700). Every instance has N = h·r, r ≥ 5 prime,
r² ∤ N, r ∤ p − 1, and is ordinary.

For each instance the binary enumerates every (a, b) ∈ F_p² with trace t. It
forms F_p-isomorphism classes (canonical minimum of (u⁴a, u⁶b) over
u ∈ F_p^*) and every pointed class (E, P), P ∈ G_E \ {0}, up to
F_p-isomorphism (canonical minimum of (u⁴a, u⁶b, u²x, u³y)). It compares
these with Σ_O h(O) and Σ_O h(O)(r−1)/|O^*|. Class numbers come from counting
reduced primitive forms, independently of the curves. For the families with
special D, j = 0 ⇔ O = Z[ζ₃] and j = 1728 ⇔ O = Z[i].

| D_π | p | r | orders: D (h, \|O^*\|) | iso classes meas/pred | \|X_1\| meas/pred | split by j (meas = pred) |
|--:|--:|--:|:--|:--|:--|:--|
| −12 | 103 | 7 | −12 (1, 2); −3 (1, 6) | 2 / 2 | 4 / 4 | j=0: 1; other: 3 |
| −16 | 173 | 37 | −16 (1, 2); −4 (1, 4) | 2 / 2 | 27 / 27 | j=1728: 9; other: 18 |
| −36 | 109 | 5 | −36 (2, 2); −4 (1, 4) | 3 / 3 | 5 / 5 | j=1728: 1; other: 4 |
| −75 | 109 | 13 | −75 (2, 2); −3 (1, 6) | 3 / 3 | 14 / 14 | j=0: 2; other: 12 |
| −147 | 109 | 31 | −147 (2, 2); −3 (1, 6) | 3 / 3 | 35 / 35 | j=0: 5; other: 30 |
| −744 | 307 | 11 | −744 (12, 2) | 12 / 12 | 60 / 60 | — |
| −515 | 311 | 113 | −515 (6, 2) | 6 / 6 | 336 / 336 | — |
| −523 | 313 | 31 | −523 (5, 2) | 5 / 5 | 75 / 75 | — |
| −739 | 317 | 31 | −739 (5, 2) | 5 / 5 | 75 / 75 | — |

The j = 0 and j = 1728 rows confirm the unit-quotient count (r−1)/6 and
(r−1)/4. A count with O^* = {±1} would predict 3, 18, 2, 6 and 15 for those
fibres instead of 1, 9, 1, 2 and 5. **So Lemma C as stated (O^* = {±1})
does not cover j ∈ {0, 1728}. Its ±1 formula would be wrong there, and F5
is the correct general form.**

Action tests (fundamental instances). Each test uses Vélu along the rational
kernel E(F_p)[ℓ] = E[(ℓ, π−1)], for small ℓ ∥ N with ℓ ∤ p−1, plus
scaling by a primitive root d₀ mod r (the principal class (d₀)).

* T1, transitivity: the BFS orbit of one pointed curve equals the full
  preimage in X_1 of the curves it reaches. It is all of X_1 in 3/3
  instances where ℓ generates Cl. It is the 30-element preimage of a
  6-element subgroup when h = 12 and ℓ = 5 generates only an index-2
  subgroup. Every step stayed inside X_1, and every Vélu image was on the
  curve and had order r.
* T2, freeness on ⟨[𝔩]⟩ ⊂ Cl_𝔯. 𝔩^k = (α) is found from the norm equation
  u² − D v² = 4ℓ^k with α ∈ (ℓ^k, π − λ_k), where λ_k is the Hensel lift of
  the root 1. This is independent of the walk. The predicted pointed cycle
  length is k·ord(e(α) in F_r^*/{±1}), and the measured length is the walk.
  Matches 4/4: (k = 6, cycle 30), (6, 336), (5, 75), (5, 15). In the last
  case the cycle (15) is shorter than |X_1| (75), so a non-trivial
  stabiliser would have been visible. The class order k from the norm
  equation equals the curve-level walk period in 4/4.

`"ALL_OK": true`. Output sha256
`5140d801ee7cf448807708bd4fdcf787b67ed9f59b1ae7146c444c4395ceb684`. A second
run was byte-identical. Source `check/src/main.rs` sha256
`e7fdef1a2a844d0a80849d2937959e87a36061cedbed6c1af141629aa0c30689`. Wall
time is under 1 s. Limits: toy p < 700 and ℓ ≤ 13. Only maximal orders get
the action tests; non-maximal orders get count tests only. A count test is a
consistency check on h(O) and |Aut| and does not prove the theorem. During
development one Vélu Y-formula bug was caught by the on-curve assertion and
fixed before any recorded run. The first T1 design also compared the orbit
with all of X_1, which is wrong when ℓ does not generate Cl; it was corrected
to the preimage test. The recorded output above is from the final source.

## 5. Recommended atlas status for `LEAD-STR-class-group-ecdlp-bridge`

**NARROWED.** Record it as closed_obstructed **for the stated generic scope
only** (§3, "Closed in the model"), with the five residuals in §3 linked by
id. Do not record it as KILLED.

Reasons:

1. The exit criterion ("write and review the simulation lemma … If it holds,
   close the bridge") is met at its own scope. This review finds every lemma
   HOLDS or HOLDS-WITH-FIX, with no fatal error, so the map/label bridge
   closes.
2. The lead's definition includes CM class points, CRT class polynomials and
   Heegner/Hecke correspondences "linked to the scalar k". Its non-generic
   readings (representation, char-0 lifts, GHS) are explicitly outside a
   GGM lemma, so a lead-wide KILLED would overclaim.
3. Preconditions before the atlas edit: apply F1–F12 to THEORY.md and
   README.md; commit the directory, since it is currently untracked (first
   review, procedural item); mint pcc claims; and note that standing rests
   on a model review plus Thm 15.1, which is itself unverified. A compiled
   Lean `tagged_revealed_card_le` (THEORY.md §9) would turn the Lemma S core
   into checked evidence. Lemma C should be cited as ACELV/GPV, not as a lab
   result.

## 6. Sources checked

* arXiv 2407.14450v1 (= IACR ePrint 2024/1172), Arpin, Castryck, Komada
  Eriksen, Lorenzon, Vercauteren, "Generalized class group actions on
  oriented elliptic curves with level structure". Fetched as HTML on
  2026-12-03; read Remark 3, Lemma 2, Thm 3.1, Thm 3.2 with proof, Prop. 1
  and the Λ = {1} prime-𝔪 example, the GPV/DLP remark, and the reference
  list.
* Galbraith, Perrin, Voloch, "CSIDH with level structure", ePrint 2023/1726.
  Taken from ACELV's reference list; the paper was **not** fetched.
* Castryck, Houben, Merz, Mula, van Buuren, Vercauteren, "Weak instances of
  class group action based cryptography via self-pairings", CRYPTO 2023,
  ePrint 2023/549. The **abstract** was fetched. The PDF request returned a
  Cloudflare challenge page, so the body was **not** read, and theorem
  numbers are not cited.
* Castryck, Sotáková, Vercauteren, "Breaking the decisional Diffie–Hellman
  problem for class group actions using genus theory", CRYPTO 2020, ePrint
  2020/151. Abstract fetched.
* Cited from memory, not re-read: Shoup (EUROCRYPT 1997); Silverman AEC
  III.4.11; Waterhouse (1969) and Schoof (1987) for the per-order class
  counts (consistent with the toy table); Jao–Miller–Venkatesan (J. Number
  Theory 2009); Boneh–Boyen (2004).
* research-kb: not available. No research-kb MCP tool is loaded in this
  subagent, so the knowledge-base-first receipt is a gap. Network access
  worked for arXiv and for the ePrint abstract pages.
* Not done, because this step was limited to writes in this directory:
  `tools/attempts.py add` record, Otto facts, lessons ledger. The
  orchestrator should record this attempt as "verifier pass, HOLDS ×5, HOLDS-WITH-FIX
  ×6, FAILS ×3 (summary statements only)".
