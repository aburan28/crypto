# Simulation lemma for class-group / CM / Hecke oracles in the isogeny-augmented GGM

Lead: `LEAD-STR-class-group-ecdlp-bridge` / `H-CLGP-63f471`. Date 2026-12-02.
Standing of every statement here: desk proof by one session, then one
independent verifier review (`review_20261203/REVIEW.md`, 2026-12-03, a model
review, not a lab checker), **[pcc:unverified]**. Fixes F1–F12 of that review
are applied below; each changed passage is tagged *(F#)*. The base theorem,
Thm 15.1 of `crypto:RESEARCH_ISOGENY_FIBERS_ECDLP.md` §15.1, is itself
unverified; this note depends on it.

## 0. Result in one paragraph

All three things a "curve-aware" class-group oracle can do are covered. The
first is to compute on curve labels: the Cl(O) action, vectorization, class
polynomials, CM points, Hecke neighbours. This never depends on the secret
logarithm, so a simulator answers it for free. The second is to move points
along φ_𝔞 or a Hecke correspondence. Every such move is an F_q-rational
isogeny, so it is one isogeny query of Thm 15.1 and acts on G by a known
scalar. The bound is (C(M+2, 2) + 1)/r, and the label queries are free and
unbounded (Lemma S) *(F2)*. The third is to invert the action on *pointed*
curves (E, P) with P ∈ G, which is vectorization of the ray class group
Cl_𝔯(O), 𝔯 = (r, π − 1). This is **exactly as hard as the DLP in G, up to a
unit**. The kernel of Cl_𝔯(O) → Cl(O) is F_r^*/e(O^*) = Aut(G)/Aut(E), so
the whole logarithm, and nothing else, sits there (Lemma C) *(F5)*. Lemma C
is a restatement of Arpin–Castryck–Komada Eriksen–Lorenzon–Vercauteren
(ePrint 2024/1172) and Galbraith–Perrin–Voloch (ePrint 2023/1726),
specialised to 𝔯 = (r, π − 1); it is not new *(F8)*. An isogeny-compatible
CM self-pairing of order r does not exist on G when e ≥ 2. A generic
bilinear oracle is still simulable (degree-2 polynomials). A concrete
non-compatible one leaks only through its target field, which is the MOV
route priced by the embedding degree (Lemma E) *(F10)*.

What is proved about leakage *(F11)*: (1) an oracle with no point input, or
one that takes points but acts as fixed known homomorphisms (H5), leaks
nothing (Lemma S); (2) pointed vectorization at Γ₁(r) level is equivalent to
the DLP up to a unit (Lemma C); (3) point-dependent maps outside H5 can leak
partial information (Lemma D(c)) and are not classified. This is not an
"iff": Lemma D(a) takes a point and leaks nothing. What remains open are
representation-level uses of CM structure (coordinates, factor bases,
summation polynomials, the rows of §15.4 that Thm 15.1 leaves open on
purpose), characteristic-0 and p-adic lifts including Heegner points, and
GHS-weak composite-field members (§7).

## 1. Setting and hypotheses

F_q is a finite field with q = p^n. 𝓘 is an F_q-isogeny class of elliptic
curves with #E(F_q) = N = h·r for every E ∈ 𝓘, and t = q + 1 − N.

| id | hypothesis | used where | needed for the bound? |
|:--|:--|:--|:--|
| H1 | r prime, r ∤ h (so r² ∤ N) | G_E := E(F_q)[r] is the unique order-r subgroup of E(F_q) for every E ∈ 𝓘; dichotomy ψ(G_E) ∈ {G_{E'}, 0} | yes (as in Thm 15.1) |
| H2 | prime order of G (part of H1) | Lemma D: E/⟨P⟩ depends only on [P = O]; Shoup's linear-polynomial argument | yes |
| H3 | embedding degree e ≥ 2, i.e. r ∤ q − 1 | r splits in every order O ⊇ Z[π] and is prime to its conductor (§2) and 𝔯 ≠ 𝔯̄; clean form of Lemma C | no for Lemma S; yes for Lemma C as stated (if r ∣ q − 1, MOV/Frey–Rück with e = 1 applies anyway) |
| H4 | 𝓘 ordinary (π ∉ Z, p ∤ t) | Ell_O(F_q) is a Cl(O)-torsor (Deuring, Waterhouse), so the oracles of §3 are defined | defines the oracles only |
| H5 | point-level oracle maps are group homomorphisms G_E → G_{E'} fixed independently of the input point (allowed: a choice of automorphism per (curve, ideal), or a sign chosen per handle) | Lemma S | yes; this is the "curve-aware, not coordinate-aware" condition |
| H6 | r > √(\|D_π\|/3), where D_π = t² − 4q. Since \|D_π\| ≤ 4q, r > 1.16·√q suffices, which holds when h < (q + 1 − 2√q)/(1.16·√q), so for every cryptographic cofactor | the reduced-ideal overhead (Cor. S2) uses ideals of norm < r, hence prime to 𝔯 | overhead only |
| H7 | r ∤ h(O) for every O in the class *(F9)*. (The earlier, stronger form r > h(O) implies it: h(D) ≲ (√\|D\|/π)(2 + log\|D\|) with \|D\| ≤ 4q, so r ≳ q^{1/2+ε} suffices; bound quoted approximately.) | Lemma D(b): every homomorphism G → Cl(O) is trivial | Lemma D only |
| GRH | Jao–Miller–Venkatesan expander bound | Cor. S2, small-degree version with degrees ≤ (log\|D\|)^{2+δ} | overhead only |
| r ≠ p, e large, not a subfield/composite-extension curve | model fidelity: anomalous (Smart), small e (MOV), GHS | outside the lemma; these are non-generic attacks the GGM does not see | no (fidelity, not the lemma) |

"ℓ ≠ r" is **not** a hypothesis of Lemma S. An isogeny whose kernel contains
G_E (for example φ_𝔯) acts on G as λ = 0, and Thm 15.1 already allows it.
It is needed only where we want transports to be isomorphisms on G (Cor. S2,
Lemma C). There, all ideals used are prime to 𝔯 (H6).

Lemma C additionally assumes r ≥ 5 *(F5)*; for cryptographic r this always
holds. No hypothesis O^* = {±1} is made anywhere.

## 2. Two arithmetic facts

**Fact 1 (r and the discriminant).** If r ∣ N then
t² − 4q ≡ (q − 1)² (mod r). *Proof.* t = q + 1 − N ≡ q + 1, so
t² − 4q ≡ (q+1)² − 4q = (q−1)². ∎ Under H3, D_π is a non-zero square
mod r. So r ∤ [O_K : Z[π]], r splits in O_K and in every order
O ⊇ Z[π], and π acts on E[r] with the distinct eigenvalues 1 and q.

**Fact 2 (the eigen-character).** Put 𝔯 = (r, π − 1) ⊂ O. Then O/𝔯 ≅ F_r,
and the ring map e: O → F_r, α ↦ α mod 𝔯, is the eigenvalue of α on
G_E = E[𝔯] = ker(π − 1) ∩ E[r]. *Proof.* G_E ⊂ E(F_q) is the
π-eigenline for eigenvalue 1 (H1). Each α ∈ O = End(E) commutes with π, so
it preserves that eigenline and acts on it by a scalar. This gives a ring
homomorphism O → End(G_E) = F_r with kernel 𝔯. ∎ The conjugate ideal
𝔯̄ = (r, π − q) cuts out the other eigenline G'_E. For α = (u + vπ)/2 one
has e(α) = (u + v)/2 mod r and e(ᾱ) = (u + vq)/2 mod r.

## 3. The oracles, stated precisely

Curves are named by **labels**: an F_q-isomorphism-class invariant together
with a fixed public model, for example j(E) plus a canonical Weierstrass
equation. Points of G_E are named by **handles** σ_E(P). Here σ_E is an
independent uniformly random injection per curve, sampled lazily the first
time a curve is touched. All answers are tagged with the curve label.

Label oracles. The input is labels and ideals only; no handle is an input.
* `ACT(E', [𝔞])` returns the label of [𝔞]*E' = E'/E'[𝔞], for any O and any
  class [𝔞] ∈ Cl(O), given as a reduced form or as an ideal.
* `VEC(E', E'')` returns [𝔞] ∈ Cl(O) with [𝔞]*E' = E'' (class-group
  vectorization), or ⊥.
* `CM(O)` returns the roots in F_q of the ring class polynomial H_O, and the
  labels of Ell_O(F_q).
* `HECKE_lab(E', ℓ)` returns the labels of the targets of the F_q-rational
  ℓ-isogenies from E' (X_0-level Hecke correspondence, volcano edges),
  together with their directions (ascending, horizontal, descending).
* `END(E')` returns O = End(E'), the structure of Cl(O), and for any
  α ∈ O its eigenvalue e(α) ∈ F_r (Fact 2). For any rational isogeny ψ it
  returns the scalar λ_ψ with respect to the chosen generators. This is the
  "λ_ψ known" clause of Thm 15.1.

Point-level oracles.
* `TR(E', 𝔞, H)`: H = σ_{E'}(P) with P ∈ G_{E'}. The oracle returns
  σ_{E''}(φ_𝔞(P)), where E'' = [𝔞]*E' and φ_𝔞: E' → E'' is the isogeny with
  kernel E'[𝔞] composed with a fixed isomorphism onto the label model of E''.
  `TR⁻¹` is the same for the inverse of φ_𝔞 on G, which exists when 𝔯 ∤ 𝔞.
* `HECKE_pt(E', ℓ, H)` returns the handles of ψ(P) for every F_q-rational
  ℓ-isogeny ψ from E'. That is at most ℓ + 1 handles, at most 2 of them
  horizontal. The sum form Σψ̂ψ(P) = (ℓ+1)ℓ·P is a special case. Also the
  diamond operator ⟨d⟩: H ↦ σ(dP).
* `SAMPLE(E')` returns a handle of a uniformly random element of G_{E'}
  (hash-to-curve, then cofactor clearing).

Pointed oracles. These are outside the lemma, and Lemma C shows why.
* `PVEC((E', H'), (E'', H''))` returns the class [𝔞] ∈ Cl_𝔯(O) with
  [𝔞]*(E', P') = (E'', P''), where [𝔞]*(E', P') := (𝔞*E', φ_𝔞(P')).

Bilinear oracles. These are also outside the lemma; see Lemma E.
* `SP(H₁, H₂)` returns a self-pairing T(P₁, P₂) ∈ μ_r ⊂ F_{q^e}^*.

## 4. Lemma B (transport is a known scalar)

**Lemma B.** Under H1, H3 and H4, take E ∈ Ell_O(F_q) and an invertible
ideal 𝔞 ⊂ O (equivalently, for the action, one prime to the conductor f)
*(F1)*. Both Silverman III.4.11 and the statement 𝔞^k = (α) below need 𝔞
invertible. Note 𝔯 ∣ 𝔞 iff E[𝔞] ⊇ G_E. The isogeny φ_𝔞 maps G_E onto
G_{𝔞*E} if 𝔯 ∤ 𝔞, and maps it to 0 if 𝔯 ∣ 𝔞. Suppose the class of 𝔞 has order k and 𝔞^k = (α). Then the
composite E → 𝔞*E → … → 𝔞^k*E ≅ E is ε·α for a unit ε ∈ O^*, and on G_E
it acts as the scalar ε·e(α) ∈ F_r.

*Proof.* φ_𝔞 is F_q-rational: π ∈ O commutes with 𝔞, so E[𝔞] is
Galois-stable. The kernel E[𝔞] meets G_E = E[𝔯] exactly when 𝔯 ∣ 𝔞. With
G_E of prime order, the image is G_{𝔞*E} or 0 (Thm 15.1's dichotomy). The
composite has kernel E[𝔞^k] = E[α] and so equals α up to an automorphism
(Silverman III.4.11). Its action on G_E is then Fact 2. ∎

The toy check in §8 verifies the eigenvalue formula numerically for
𝔞 = 𝔩 = (3, π − 1).

## 5. Lemma S (simulation lemma) and its overhead

**Lemma S.** Assume H1, H2 and H5. Let A be an algorithm in the
isogeny-augmented generic group model of Thm 15.1, extended in four ways:
the curves are all of 𝓘, created lazily; A may call the label oracles of §3
without limit and without charge; A may call `TR`, `TR⁻¹`, `HECKE_pt`,
`SAMPLE`, the group oracles and the isogeny oracles of Thm 15.1; and A
starts with the handles σ_{E₁}(g₁) and σ_{E₁}(Q₁), Q₁ = x·g₁. Let M be the
total number of handles A's point-level calls return: one per group, isogeny,
`TR`, `TR⁻¹` or `SAMPLE` call, and at most ℓ+1 per `HECKE_pt(·, ℓ, ·)` call. M counts
*handles*: every negation, and every unit twist chosen per handle under H5,
is one handle *(F3)*. A comparison with the √(πr/4) of rho with the negation
map must therefore convert units; Lemma S claims only the exponent.
Then *(F2)*

  Pr[A outputs x] ≤ (C(M+2, 2) + 1)/r = ((M+2)(M+1)/2 + 1)/r

for uniform x ∈ Z/r. The probability is over x, the encodings and A's coins.
This is the single form used in §0, here and in README.md; the looser
(M+2)²/(2r) + 1/r and (M+2)²/r + 1/r are implied but are not the stated
constant.

*Proof.* Use Shoup's simulator with one polynomial table per curve.

1. *Generators.* For every E ∈ 𝓘 fix a generator g_E of G_E. Only the
   choice for E₁ is given to A. The simulator, which is computationally
   unbounded, knows λ_ψ ∈ F_r with ψ(g_E) = λ_ψ·g_{E'} for every rational
   isogeny ψ (Lemma B, or direct computation). These scalars depend only on
   public data and the generator choice, never on x.
2. *Polynomials.* Each handle on curve E is stored as a linear polynomial
   F(X) = a + bX ∈ F_r[X], meaning the element F(x)·g_E. The initial handles
   are 1 and X on E₁. Group operations add or negate polynomials on the same
   curve. An isogeny query, or `TR` along φ_𝔞, multiplies by λ_ψ (by Lemma B
   this is e(·)-computable, or 0) and moves the polynomial to the target
   curve's table. `TR⁻¹` multiplies by λ_ψ^{-1}. `HECKE_pt` applies this to
   each of the ≤ ℓ+1 isogenies. `SAMPLE` inserts a constant c drawn
   uniformly by the simulator. A per-handle automorphism choice (H5)
   multiplies by a unit of O acting as ±1, or as a 4th or 6th root of unity
   mod r. The simulator picks it, so the result is still a known linear
   polynomial. Every handle therefore carries a linear polynomial whose
   coefficients the simulator knows.
3. *Answers.* A fresh handle is a fresh random string for that curve, unless
   the polynomial already occurs in the curve's table, in which case the old
   handle is returned. Label oracles are answered by honest computation from
   public data: labels, ideals, O, q and t. Their inputs contain no handle,
   so their answers are functions of public data alone and are identical in
   the real and simulated games.
4. *Failure event.* The real and simulated games differ only if two
   *distinct* polynomials F ≠ F' in the *same* curve's table satisfy
   F(x) = F'(x). Handles on different curves are never compared, because
   their tags differ. F − F' is a non-zero polynomial of degree ≤ 1, so this
   happens for at most one x. There are at most M + 2 polynomials in total,
   so at most C(M+2, 2) unordered pairs (per-curve tables only reduce the
   count), and the failure probability is at most C(M+2, 2)/r. `SAMPLE`
   constants and the hidden generators g_E are independent of x. Outside
   the failure event A's view is independent of x, and its guess is right
   with probability 1/r. ∎

**Corollary S1 (any-degree model: overhead 1).** In Thm 15.1's model, where
every F_q-rational isogeny of any degree is one oracle call, each
`TR`/`TR⁻¹` call is one isogeny call and each `HECKE_pt(·, ℓ, ·)` call is at
most ℓ + 1 isogeny calls. Label calls cost 0 queries. Hence a curve-aware
Cl(O)/CM/Hecke algorithm with Q_act transport calls and Q_hk Hecke calls is
an algorithm of Thm 15.1 with Q ≤ Q_grp + Q_iso + Q_act + Σ(ℓ_i + 1) queries.

**Corollary S2 (restricted-degree models: call counts) *(F4)*.** Suppose
only isogenies of prime degree ≤ B are oracle calls, besides group
operations. S2 is **not needed for the lower bound**: Lemma S already treats
`TR` as one linear map, and a lower bound in the any-degree model (S1)
implies one in any model with fewer oracles. S2 only matters if one wants to
*realise* `TR` with restricted-degree calls, and then it states a call
count, not a cost.
* *Reduced-ideal model, unconditionally, under H6.* (This was called
  "small-degree"; it is not: the degrees reach √(|D|/3) ≈ 1.15·√q, about
  2^128 for a 256-bit q, and §16.3 of the parent note prices one such
  evaluation above rho.) Every class has a representative 𝔞' of norm prime
  to f·r and of size O(√|D|), up to a factor that changes no exponent; for
  the maximal order the reduced form gives norm ≤ √(|D|/3). Prime to f, it
  factors into invertible primes. Since N(𝔞') < r it is prime to 𝔯. It
  factors into O(log|D|) prime ideals, each of norm O(√|D|). From
  𝔞·(β) = 𝔞'·(γ) with β, γ prime to 𝔯, Lemma B gives
  φ_𝔞 = (known scalar e(γ)/e(β), times a unit) · φ_{𝔞'} on G. One `TR`
  therefore takes O(log|D|) isogeny calls of degree O(√|D|), plus at most
  2⌈log₂ r⌉ group operations for the scalar.
* *Under GRH (Jao–Miller–Venkatesan 2009).* With B = (log|D|)^{2+δ}, every
  class is a product of O(log|D|) primes of norm ≤ B. The call count is then
  O(log|D|) calls of degree ≤ B plus 2⌈log₂ r⌉ group operations. The
  smoothing step (writing a given class as such a product) is done by the
  unbounded simulator and is **not priced**; classically it is
  subexponential.
* In both cases M grows by a factor polylog(q). The bound stays
  Ω(√r/polylog q) queries for constant success probability, so the exponent
  1/2 is unchanged.

Labels need not be computed by the algorithm in the GGM, since the
simulator is unbounded. In the real world, `VEC` for large h is the
subexponential vectorization problem, but even free it adds nothing (Lemma S).

## 6. Where the simulation stops: the exact obstructions

**Lemma C (pointed action = DLP).** *(F5–F8.)* This is a restatement, not
a new result: it is Arpin–Castryck–Komada Eriksen–Lorenzon–Vercauteren
(ACELV; arXiv 2407.14450 = ePrint 2024/1172, Thm 3.1, Thm 3.2, Prop. 1 and
their worked example with Λ = {1}, 𝔪 = (f, √−p − 1)), who attribute the
ray-class observation to Galbraith–Perrin–Voloch, "CSIDH with level
structure" (GPV, ePrint 2023/1726, Prop. 2.5). It is specialised here to
𝔪 = 𝔯 = (r, π − 1) and G = E(F_q)[r]. "Up to F_q-isomorphism" agrees with
ACELV's "up to K-oriented isomorphism" once the orientation is normalised
by ι(π) = Frobenius, since an F_q-isomorphism commutes with Frobenius.

Assume H1, H3, H4 and r ≥ 5. Let X_1(O) be the set of pairs (E, P) with
E ∈ Ell_O(F_q) and P ∈ G_E \ {0}, up to F_q-isomorphism. Let
Cl_𝔯(O) = I_O(𝔯)/P_{O,1}(𝔯) be the ray class group: invertible ideals prime
to 𝔯 modulo principal ideals (β) with β ≡ 1 mod 𝔯 *(F7)*. (Choosing
representatives prime to r·f is allowed but stronger than needed: an ideal
divisible by 𝔯̄ but not by 𝔯 still maps G onto G.) Then:
(o) (O/𝔯)^* = F_r^*, and the unit map O^* → F_r^*, u ↦ e(u), is injective:
for r ≥ 5 none of 1 − (−1), 1 − i, 1 − ζ₃ lies in 𝔯 (norms 4, 2, 3) and
1 − ζ₆ is a unit. So |O^*| divides r − 1.
(i) Cl_𝔯(O) acts on X_1(O) by [𝔞]*(E, P) = (𝔞*E, φ_𝔞(P)), and the action
is free and transitive.
(ii) There is an exact sequence (ACELV Prop. 1 with Λ = {1})
1 → O^* → (O/𝔯)^* → Cl_𝔯(O) → Cl(O) → 1, with left map u ↦ e(u). The
kernel K = ker(Cl_𝔯(O) → Cl(O)) ≅ F_r^*/e(O^*) has order (r − 1)/|O^*|. It
acts on the fibre over E, which is (G_E \ {0})/Aut(E), by scaling through
(d) ↦ [d]. Hence
|Cl_𝔯(O)| = |X_1(O)| = h(O)·(r − 1)/|O^*|,
which is h(O)(r − 1)/2 except for O = Z[i] (divide by 4, j = 1728) and
O = Z[ζ₃] (divide by 6, j = 0). The second case is **the secp256k1 crater**
(j = 0, h = 1).
(iii) `PVEC` and the ECDLP in G are equivalent **up to a unit**. DLP from
`PVEC` takes 1 `PVEC` call, one principal-generator extraction (β with (β)
equal to the returned class; polynomial time by lattice reduction or
Cornacchia, unpriced in the GGM), and at most |O^*| ≤ 6 equality tests
d·g = Q over d ∈ e(β)·e(O^*). `PVEC` needs 1 DLP call, 1 `VEC` call and
1 `TR` call. This is ACELV's closing remark that vectorization with level
structure reduces to Cl(O) vectorization "potentially at the cost of a
discrete logarithm computation" ([GPV23, Alg. 2]), made exact here.

*Proof.* Well defined: (β) with β ≡ 1 mod 𝔯 acts as e(β) = 1 on G
(Fact 2), so it fixes (E, P). Transitive: Cl(O) is transitive on
Ell_O(F_q) (H4), and on a fibre (d) acts as P ↦ dP, which is transitive on
G \ {0} because O/𝔯 ≅ Z/r. Free (direct argument, ACELV Thm 3.2; it needs no
count) *(F6)*: suppose [𝔞]*(E, P) ≅ (E, P). Then 𝔞 = (β) is principal and
β·P = u(P) for some u ∈ Aut(E) = O^*. So e(βu^{-1}) = 1, hence
(β) = (βu^{-1}) with βu^{-1} ≡ 1 mod 𝔯, which is trivial in Cl_𝔯(O).
(o) is the norm computation above. (ii) follows from the sequence and (o);
the count then agrees with |X_1(O)| as a consistency check. (iii) Given
`PVEC`, call it on (E, g) and (E, Q). The answer lies in K; extract a
generator β of a representative, so the answer is the class of (e(β)), and
x ∈ e(β)·e(O^*). Test the at most |O^*| candidates against Q. Conversely,
`VEC(E', E'')` gives 𝔞, and `TR` gives φ_𝔞(P') = μ·P''. A DLP call in
G_{E''} gives μ. Return [𝔞·(d)] with d ≡ μ^{-1}. ∎

*Exact toy check* (`review_20261203/check/`, native Rust, deterministic,
[pcc:unverified]): 9 instances with p < 700 (D_π ∈ {−12, −16, −36, −75,
−147} and 4 fundamental discriminants, h = 5..12) match the predicted
number of isomorphism classes, |X_1(O)| and the per-j split in 9/9. The
j = 0 and j = 1728 fibres have size (r − 1)/6 and (r − 1)/4 (measured 1, 9,
1, 2, 5, against 3, 18, 2, 6, 15 under a ±1-only count). On the 4
fundamental instances, transitivity and freeness of the pointed Vélu walk
hold in 4/4.

*Reading.* Cl_𝔯(O) is an extension of the class group, which carries no
information about x (Lemma S), by K = Aut(G)/Aut(E) ≅ F_r^*/e(O^*). The
secret lives entirely in K, where an element is "scale by x, up to a unit". The fact that K ≅ F_r^* is
abstractly a group with subexponential DLP does not help. The problem is to
vectorize the torsor G \ {0} under scaling, and that problem is the ECDLP by
definition. An oracle that inverts the Γ₁(r)-level action (CM points on
X_1(r) over F_q, Shimura reciprocity on pointed CM curves) therefore leaks
exactly the logarithm. Γ₀(r)-level data leaks nothing, because X_0 data
(E, G_E) is determined by E. This is not an "iff" for all point-taking
oracles: Lemma D(a) takes a point and leaks nothing, and D(c) is
unclassified *(F11)*. So "the CM/Galois action on X_1(r) CM points" and "ECDLP"
are the same problem, which is a reformulation and not a bridge.

**Lemma D (point-to-label maps).** Assume H2.
(a) The map P ↦ label of E/⟨P⟩ on G_E depends only on [P = O]. So it is
simulable by one equality test (⟨P⟩ = G_E for P ≠ O). If P ranges over E(F_q)
instead of G_E, it reveals only the component of P outside G_E, which is
Pohlig–Hellman information.
(b) Under H7 (r ∤ h(O)) every group homomorphism G_E → Cl(O) is trivial: a
homomorphism from a group of prime order r into a finite abelian group of
order h is trivial iff r ∤ h *(F9)*.
(c) A map from points to labels or classes that is not a homomorphism and
depends on coordinates is *not* covered. This is the representation layer
(§15.4 rows 4–6), and Lemma S makes no claim about it.

**Lemma E (self-pairings).** Let T: G × G → μ_r be non-degenerate and
bilinear with T(g, g) ≠ 1.
(a) If T is given as an oracle into a target group that is also generic,
the simulation of Lemma S extends: target-group handles carry polynomials of
degree ≤ 2, and the bound becomes ≤ (2·C(M+2, 2) + 1)/r
= ((M+2)(M+1) + 1)/r (Schwartz–Zippel, 2/r per pair). There is no exponent change. This is the standard
generic-bilinear-group bound (Boneh–Boyen 2004 style).
(b) *(F10)* Castryck, Houben, Merz, Mula, van Buuren and Vercauteren, "Weak
instances of class group action based cryptography via self-pairings"
(CRYPTO 2023, ePrint 2023/549), state in their abstract that the order m of
a non-trivial self-pairing with cyclic domain that is compatible with
isogenies between O-oriented curves necessarily satisfies m ∣ Δ_O (and
2m ∣ Δ_O if 4 ∣ Δ_O) and is not a multiple of the characteristic; conversely
such pairings exist for every m meeting these conditions. By Fact 1, under
H3 r ∤ Δ_O for every O ⊇ Z[π], so **no isogeny-compatible self-pairing of
order r exists on G**. (Only the abstract was read; the PDF was not
reachable.) A concrete bilinear map that is *not* isogeny-compatible and is
non-degenerate on G × G moves the DLP into μ_r ⊂ F_{q^e}^* via
T(Q, g) = T(g, g)^x. That is MOV/Frey–Rück, priced by e = ord_r(q). With e
large it is out of reach. With e = 1 (H3 fails) the lemma does not apply.

The genus characters of Castryck, Sotáková and Vercauteren (CRYPTO 2020,
ePrint 2020/151), χ: Cl(O) → {±1}, are functions of the two *curves*
(E, E′). They are label-layer oracles, so Lemma S makes them free and they
carry no information on x. They are also the reason the lemma keeps label
oracles free and unbounded: such characters really are computable.

## 7. What this closes, and what it does not

Closed uniformly at the map/label layer, in the isogeny-augmented generic
group model (exponent 1/2, overhead as in S1/S2; [pcc:unverified]):
* Cl(O) action and vectorization oracles, including free subexponential
  class-group computation (Hafner–McCurley, CRT class polynomials).
* Crater/floor cycles and volcano walks, including VFCG-ρ ("constant-factor
  at best", which here is ≤ 1 in queries). The secp256k1 floor class group
  h(−3ℓ²) > 1 and the P-192 marked orbit are instances.
* CM class points (roots of H_O), Hecke correspondences on X_0 and on
  points, and diamond operators.
* "Read k from the class-group action": a principal ideal acts as e(α), a
  known scalar (Fact 2). This is the integer a + b of
  `ecdlp_subexp_ideas_20261110` line 150.
* Pointed / X_1(r)-level actions on F_q-curves (the reductions of Γ₁(r) CM
  points): equivalent to the DLP up to a unit (Lemma C), so they are a
  reformulation, not a reduction *(F12)*.
* Genus characters (CRYPTO 2020): label oracles, free (Lemma S).
* CM self-pairings: none isogeny-compatible of order r when e ≥ 2; a
  non-compatible one is MOV (Lemma E).

Not closed, because the lemma is in the generic model:
* CM structure used to choose *coordinates*: factor bases, summation
  polynomials, quotient coordinates. These are §15.4 rows 4–6 and the
  index-calculus program.
* Lifts to characteristic 0 or to Q_p (Smart, xedni, canonical lifts), and
  Heegner points and other characteristic-0 CM points used as more than
  their F_q-reductions *(F12)*. These are not isogeny oracles.
* Composite extension fields with GHS-weak members of the class.
* Point-dependent oracles outside H5 (Lemma D(c)), for example a
  normalisation chosen per point from its coordinates.
* Embedding degree e = 1 (H3 fails): already MOV with e = 1.

Candidate lead homes for the open items (found by grep in the review; atlas
statuses not checked): representation level `LEAD-STR-special-j-ic-semaev`,
`LEAD-STR-small-cm-disc-nonunit-endo`,
`LEAD-STR-class-representative-ic-selection`; lifts
`LEAD-TRF-cm-canonical-lift-heights`,
`LEAD-ICP-char0-lifting-xedni-smoothness`, `LEAD-TRF-anomalous-padic-lift`;
GHS `LEAD-TRF-ghs-binary-composite`,
`LEAD-STR-isogeny-walk-weak-neighbour`.

Consistency check with Lemma T (`non_semaev_decomposition_20261113` §4).
Hecke and class-point relations among base points still need a generic
target attachment. Lemma S says more: even the attachment of the target
through class-group transports is generic.

## 8. Toy check of Lemma B [pcc:unverified]

`check_transport.py`, seeds in `SEEDS.json`, raw output in
`raw_transport.jsonl`. Eight frozen replicates use p ∈ [3·10³, 4·10⁴]
with p ≡ 11 mod 12, and walk the 3-isogeny crater cycle along
𝔩 = (3, π−1) with Vélu. The measured λ lies in the predicted set
{±e(α)} in 8 of 8 replicates, and in the conjugate-ideal set {±e(ᾱ)} in
0 of 8. The joint null probability of 8 hits is 1.4·10⁻¹⁹. Both A/A controls
(basis change, and starting mid-cycle) agree in 8 of 8. Details are in README.md.

## 9. Lean feasibility (lean-instance-gate, desk check only)

The combinatorial core of Lemma S is an instance of the existing
`ECDLPGeneric.revealed_card_le` in
`crypto:research/ecdlp_foundations_20261109/lean/Generic.lean`. That theorem
works on a Finset of linear forms (a, b) ∈ ZMod p × ZMod p. Two new
pieces are needed, and both are short:
1. *Closure:* `scale (λ : ZMod p) : ZMod p × ZMod p → ZMod p × ZMod p`, with
   the lemma that isogeny/transport handles are linear forms. This is
   immediate.
2. *Tagged union:* for a family S : ι → Finset (ZMod p × ZMod p) of per-curve
   tables, prove (univ.filter fun x => ∃ i, Revealed (S i) x).card ≤ M·(M−1)
   with M = Σ (S i).card. The proof is `card_biUnion_le` plus
   `revealed_card_le` used as stated, plus Σ k_i(k_i−1) ≤ M(M−1).

Statement sketch, not compiled; there is no `lake` in this container:

```lean
theorem tagged_revealed_card_le {ι : Type*} [Fintype ι]
    (S : ι → Finset (ZMod p × ZMod p)) :
    (univ.filter (fun x => ∃ i, ECDLPGeneric.Revealed (S i) x)).card
      ≤ (∑ i, (S i).card) * ((∑ i, (S i).card) - 1)
```

Feasible, estimated at under 60 lines, and not attempted here. Note
*(F2)*: `revealed_card_le` counts ordered pairs, so this plan certifies
only the weaker (M+2)(M+1)/r + 1/r. That is enough for Ω(√r), but it is not
the constant (C(M+2, 2) + 1)/r stated in Lemma S; certifying that needs an
unordered-pair count. Lemmas B and
C need CM theory, Cl(O)-torsors and ray class groups of orders, none of
which is in Mathlib or crypto-lean. A Lean version of them is **not**
feasible cheaply; only their statements could be axiomatised as interface
assumptions.

## 10. Self-critique (weakest steps first)

1. **The GGM is the whole content.** Lemma S closes every bridge that uses
   CM/class-group structure as maps or labels. It says nothing about an idea
   that uses CM to pick a representation. "Closes CM bridges uniformly" is
   true only for the first kind. Every surviving CM idea must now name its
   representation-dependent step. That burden shift is the useful output,
   not an impossibility theorem for real curves.
2. **The label oracles must take no point input.** This is a modelling
   choice (H5). An oracle that takes handles and returns labels is covered
   only by Lemma D(a, b). An arbitrary such oracle can leak anything, D(c),
   and `PVEC` is the canonical case that leaks everything (Lemma C).
3. **Lemma C is ACELV/GPV, not new** *(F8)*. Its exact sequence and the
   count |X_1(O)| = h(O)(r−1)/|O^*| (with |O^*| = 4, 6 at j = 1728, 0) are
   now taken from ACELV Prop. 1 and Thm 3.2 and checked exactly on 9 toy
   instances (§6). The principal-generator step of C(iii) is polynomial
   time but unpriced in the GGM.
4. **Lemma E(b) rests on the CRYPTO 2023 abstract only** *(F10)*; the PDF
   was not reachable. Lemma E(a) does not depend on it, because any
   non-compatible bilinear map is at most MOV.
5. **Cor. S2** cites Jao–Miller–Venkatesan from memory, its GRH smoothing
   step is unpriced, and its unconditional variant uses degrees of order
   √q *(F4)*. None of this affects the lower bound, which does not use S2.
6. **Thm 15.1 is inherited unverified.** Lemma S re-proves its core inline,
   with lazy curves, tags and free label queries. So it stands on Shoup's
   argument and not on Thm 15.1's text. H5 is where a real oracle could fail
   to be a homomorphism, for example a normalization that is chosen per
   point from coordinates.
7. **The toy check tests Lemma B only.** It covers ℓ = 3, p < 4·10⁴, and
   cycles of length ≤ 14, a selection made before any λ was seen. It does not
   test the probability bound, which is a proof and not a measurement.
