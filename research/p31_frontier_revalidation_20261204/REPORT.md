# Subexponential index calculus for prime-field ECDLP — verification package

**Status.** As of October–December 2026 the subexponential algorithm exists in the
literature:

> Akshima, R. Bacho, Y.-H. Huang, E. Kiltz, A. Nishaburi, S. Nooripoor,
> N. Tittelbach, E. Wiedijk, *A Subexponential Time Algorithm for Elliptic Curve
> Discrete Logarithm*, v1.0, 2 Dec 2026 (github.com/bochum-crypto/subexponential-ecdl),
> and S. Liu, B. Zhang, K. Ren, *A Deterministic Subexponential-time Algorithm for
> the Discrete Logarithm Problem*, ePrint 2026/3020.

It is an **index calculus** for arbitrary prime fields: random hashed factor bases,
relations found by **Boolean tensor contraction** (the claimed ETH-refuting
machinery of [Ope26] / [Cla26] / [MP26]), then integer linear algebra and
extraction. Complexity for a b-bit prime field:

    2^{O(b / (log b)^{1/4})}.

It is **conditional** on the contraction theorem and **galactic**: the paper's own
crossover estimate is around 2^{10^15}-bit groups, so it does not affect deployed
curves. Nothing in this package changes that; the point is that the algorithm and
its proof now exist, are understood here, and the classical skeleton has been run
end to end.

---

## 1. The algorithm (index calculus, prime field)

Group G = E(F_p) of known prime order r, generator P, target Q = [ξ]P.

1. **Hashed factor bases.** Pick a prime h with 2^ℓ ≤ h < 2^{ℓ+1} (ℓ = bit length
   of p). For i = 1..m draw α_i ∈ F_h*, β_i ∈ F_h and set

       F_i = { A ∈ G : (α_i·A + β_i) mod h < τ },      L ≈ n^{1/m},

   with τ = ⌈h·L0/n⌉, L0 = max(n^{1/m}, 10m). Each F_i has expected size L; the
   hash is universal, so membership is a cheap predicate and the bases are
   independent. This replaces "smoothness", which does not exist on E(F_p).

2. **Relation collection.** For random u, v ∈ Z_r set R = [u]P + [v]Q and find

       R = A_1 + ... + A_m,   A_i ∈ F_i.

   Lemma 10 (coverage): for every R this has probability > 2/5 over the seed once
   L ≥ max(n^{1/m}, 10m). The decomposition is found by encoding the language
   "A_1..A_m ∈ F_1×...×F_m and ΣA_i = R" as a Boolean tensor network of
   O(ms) edges — m−1 chained copies of the group-operation encoding plus
   membership gadgets — and running the contraction solver, fixing interface bits
   one at a time (Lemma 1).

3. **Matrix.** Collect K0 = ⌊10mL⌋ + 1 relations (at most B = 20K0 attempts).
   The column set C = {(i, A_k,i)} has |C| ≤ Σ|F_i| ≤ 10mL < K0, so the
   0/1 matrix M ∈ {0,1}^{K0×|C|} has a nontrivial left kernel.

4. **Kernel.** Compute a primitive λ ∈ Z^{K0} with λᵀM = 0 (integer kernel).

5. **Extract.** U = Σ λ_k u_k, V = Σ λ_k v_k. Correctness: [U]P + [V]Q = O, so
   U + Vξ ≡ 0 mod r; if gcd(V, r) = 1 return ξ = −U·V^{-1} mod r. Since V is
   uniform in Z_r, this succeeds with probability φ(r)/r.

One trial succeeds with probability ≥ 1/10 (Lemma 14), so the expected number of
trials is O(log r).

### Complexity

With solver time T(s) and the encoding size s = O(b):

    cost = poly(s, n^{1/m}) · T(c·m·s) = 2^{O(log n/m + m s/√log s)},

and m = ⌈(log s)^{1/4}⌉ balances the two terms at

    log n/m ≤ s/(log s)^{1/4},     m s/√log s = s/(log s)^{1/4},

giving 2^{O(s/(log s)^{1/4})} = 2^{O(b/(log b)^{1/4})}. This is 2^{o(b)} but not
2^{O(b^{1−ε})}. It does not contradict Shoup's generic lower bound: the
decomposition oracle reads point coordinates, which a generic algorithm cannot.

The exponent crosses the rho exponent b/2 as soon as (log b)^{1/4} > 2, i.e.
b > 2^16: the subexponential exponent is 0.848·(b/2) at b = 2^31 and
0.595·(b/2) at b = 2^128. The entire practical gap is therefore constants: the
paper's operation-count estimate puts the crossover at log2 b ≈ 10^15, which is
why this is a structural result, not a threat.

---

## 2. Why it is correct (the proof chain, re-checked)

| step | statement | check |
|---|---|---|
| Thm 1 [Ope26 D.1] | contraction of a BTN with s edges and degree O(s^{9/10}) in 2^{O(s/√log s)}, poly space | **external assumption** |
| Lemma 1 | a solver that decides Contract(BTN) > 0 finds a word of an encoded language in (s+1)T(s) | prefix counts satisfy C(u)=C(u0)+C(u1); re-derived, correct |
| Lemma 10 | coverage > 2/5 for L ≥ max(n^{1/m},10m) | E[X]=L^m/n; second moment gives Pr ≥ 1/(n/L^m+(1+1/L)^m) > 1/(1+e^{1/10}); re-derived, confirmed by Monte Carlo (§3) |
| Lemma 11 | decomposition language encoded with ≤ c·m·s edges and degree D(s) | m−1 chained group-op copies + O(ℓ) membership gadgets per slot; size/degree reconciled |
| Lemma 12 | primitive integer kernel vector in poly time | SNF argument; correct |
| Lemma 13 | correctness and success φ(r)/r | V uniform because λ is primitive and the map v ↦ Σλ_k v_k is a surjective homomorphism; correct |
| Lemma 14 | trial reaches extraction w.p. ≥ 1/10 | good seed ≥ 3/20, relations within 20K0 attempts ≥ 3/4; ≥ 9/80; correct |
| Lemma 15, Thm 2 | cost poly(s,n^{1/m})·T(cms) | B = O(m n^{1/m}+m²); matrix/ker steps poly; correct |

The only unproved ingredient is Theorem 1 (the Boolean tensor contraction bound).
The paper states it is conditional on [Ope26]; footnote 4 notes that the
[Cla26]/[MP26] counting machinery gives the same bound, so the ECDLP conclusion
does not rest on a single preprint. The Lean formalization in the artifact covers
correctness and success probability, not the runtime analysis.

---

## 3. Independent empirical validation (this package)

All runs use the actual algorithm above with the decomposition search done
directly (the toy analogue of the contraction oracle: at these sizes the m-sum is
tiny). Files: `toy2.sage`, `runs.jsonl`.

End-to-end key recovery, one trial each:

| p | n = #E | m | ξ | relations K | columns | attempts | result |
|---|---|---|---|---|---|---|---|
| 1009 | 967 | 2 | 138 | 701 | 64 | 1065 | recovered |
| 1009 | 967 | 2 | 638 | 621 | 59 | 969 | recovered |
| 1009 | 967 | 3 | 813 | 1021 | 59 | 1021 | recovered |
| 65537 | 65851 | 2 | 30940 | 5521 | 539 | 8212 | recovered |
| 65537 | 65851 | 3 | 7413 | 1261 | 113 | 2237 | recovered |
| 65537 | 65851 | 4 | 31191 | 1761 | 129 | 1761 | recovered |

Every run returned ξ with [ξ]P = Q and never an incorrect value (the algorithm
only returns on gcd(V,r)=1).

Coverage (Lemma 10), Monte Carlo over seeds:

| p | m | samples | decomposable | rate | proven lower bound |
|---|---|---|---|---|---|
| 1009 | 2 | 300 | 200 | 0.667 | 2/5 = 0.4 |
| 65537 | 3 | 200 | 137 | 0.685 | 2/5 = 0.4 |
| 65537 | 3 | 200 | 134 | 0.670 | 2/5 = 0.4 |

All three are consistent with the lemma. The column-count condition |C| < K0 held in
every run (e.g. 64 < 701, 539 < 5521), as Lemma 14 requires.

**Search step (Lemma 11 + Lemma 1).** `btn_demo.sage` builds the decomposition
network for one target on the p = 1009 curve — vertices checking A ∈ F1,
B ∈ F2 and A + B = R — contracts it exactly (3 decompositions counted), then
recovers one decomposition by fixing the 22 interface bits one at a time and
re-contracting, exactly Lemma 1's procedure. The recovered pair satisfies
A + B = R. The vertices here are the network's *interface*; the paper's
technical contribution is the compact O(b)-edge, O(b^{3/4})-degree encoding of
the same predicates (their Section 4), which is what makes the contraction
bound apply.

---

## 4. What is and is not established

**Established (modulo Theorem 1):** prime-field ECDLP is in expected time
2^{O(b/(log b)^{1/4})} by an index-calculus algorithm with random hashed factor
bases and a BTN contraction oracle; the classical skeleton (coverage, relation
collection, integer kernel, extraction) is correct and has been run end to end.

**Conditional:** Theorem 1 — the 2^{O(s/√log s)} Boolean tensor contraction
algorithm — is a claimed refutation of ETH, under review, not peer-reviewed. The
paper's own Lean artifact omits the runtime analysis. Without Theorem 1 the
decomposition step is a random m-sum with no known subexponential classical
algorithm (meet-in-the-middle is n^{1/2}).

**Not practical:** the paper's crossover with Pollard rho is estimated at
log2 b ≈ 10^15, i.e. groups of size about 2^{2^{10^15}}. For P-256 and the p31
benchmark this changes nothing; the measured index-calculus frontier in the
programme (α = 0.716, ~104 ms/target) stands.

**Not affected:** the earlier programme negatives (Semaev/Coppersmith lattices,
tableless enumeration, B sweeps) remain correct; this algorithm is a different
mechanism and does not reopen them.

---

## 5. Reproduce

```sh
cd ~/subexp
sage toy2.sage run 1009 2 1
sage toy2.sage run 65537 3 2
sage toy2.sage coverage 65537 3 200 12
sage btn_demo.sage
```

`subexp.txt` is the extracted text of the paper (from `subexp.pdf`, the authors'
repository).

### Sources

- Akshima et al., github.com/bochum-crypto/subexponential-ecdl/ (paper v1.0,
  2 Dec 2026), `subexponential-ecdl.pdf`.
- Liu–Zhang–Ren, ePrint 2026/3020 (deterministic variant, index calculus with
  tensor-network counting).
- [Ope26] OpenAI, *The Exponential Time Hypothesis is False* (Theorem D.1).
- [Cla26], [MP26]: independent ETH refutations cited by the paper.
- Galbraith, ellipticnews, 29 Oct 2026 (summary and limitations); Kanno
  commentary on ePrint 2026/3020 (constants, applicability).
