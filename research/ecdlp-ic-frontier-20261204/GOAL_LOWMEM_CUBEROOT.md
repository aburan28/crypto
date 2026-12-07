# Goal: cube root with low memory for prime-field ECDLP

Status as of 2026-12-03. Target: an algorithm for ECDLP over F_p (generic prime-order
curve) with time p^{1/3+o(1)} **and** space p^{o(1)} (polylog), i.e. no large table.

## 1. What the goal requires, quantitatively

For any table-based relation source the measured law is

    hit rate per trial = table coverage          (2.1x coverage measured at p=2^31-1:
    72,704 trials / 85 hits vs 1,180,416 table entries -> 1.17e-3 vs 5.49e-4)

so T = n/S for a pair table, and the DP-chain/advice regime satisfies S·T² = Θ(n)
(measured S·T²/n = 6–18 across the 6B rows). Consequences:

| requirement | memory needed |
|:--|:--|
| T = n^{1/3}, pair table | S = n^{2/3} (~89.5M entries, 2.1 GB at 42 bits) |
| T = n^{1/3}, DP chains | S = n^{1/3} (measured S·T² ≈ 10n) |

Both are excluded by "low memory". To get T = n^{1/3} with S = n^{o(1)} one needs a
**tableless relation source whose hit probability is n^{-1/3} per group operation** —
a bias of n^{1/6} over random sampling. No such source is known for prime fields.

## 2. The rigorous framework (structured generic-group model)

Corrigan-Gibbs–Henzinger–Wu (ePrint 2026/384): any DL algorithm that exploits
non-generic structure on a δ fraction of group elements runs in time
Ω(min{√q, 1/δ}); with S bits of advice, advantage ≤ Õ(S·T²/q + δT).

So a p^{1/3} algorithm must exploit structure on δ ≥ p^{-1/3} of the points, and the
index-calculus route costs T = |S|/γ. Pair sums give |S| = p^{1/3}, γ = p^{-1/3},
hence T = p^{2/3} — exactly the measured cold cost. The open problem is a structure
with |S|/γ = p^{1/3} and efficient factoring.

## 3. What 2026 gives (asymptotic)

**(a) Kaarelson, "A Fast Algorithm for ECDLP" (v2, Nov 2026).**
Theorem 1: for every fixed m and every curve over F_p, Las Vegas expected time
**p^{2/m+o(1)}**; the paper's memory statement (Section 9):
"The algorithms of Theorems 1 and 4 use space p^{1/m+o(1)}."
With **m = 6**: time **p^{1/3+o(1)}**, space **p^{1/6+o(1)}**. With m growing,
p^{o(1)} time (Theorem 7, conditional).
The decomposition oracle is proved in Lean (Theorem 2(ii), no hypotheses, engine
included). Crossover: proven guarantee beats rho only at
**log2 log2 p ≥ 4.372·10^7** (free schedule; 6.292·10^7 proved schedule) —
galactic. For p = 2^256, log2 log2 p = 3.

**(b) Akshima–Bacho–Huang–Kiltz–Nishaburi–Nooripoor–Tittelbach–Wiedijk,
"A Subexponential Time Algorithm for ECDLP" (Dec 2026).**
Time 2^{O(b/(log b)^{1/4})} via Boolean tensor networks. Space: Theorem 1
(Ope26, quoted in their §2) gives a contraction solver with time
2^{O(s/√log s)} and **space poly(s)**; the ECDL reduction (their Lemma 1) adds
only poly(s), and s = O(b), so the ECDL attack uses **poly(b) space** —
polylog in the group order. This dominates the cube root asymptotically with
genuinely low memory. Galactic: the engine needs s ≥ 2^217 edges, and the
estimated crossover is r ≈ 2^{2^{10^15}}.

**(c) Liu–Zhang–Ren, "A Deterministic Subexponential-time Algorithm for the
Discrete Logarithm Problem" (ePrint 2026/3020, Dec 2026).**
Deterministic p^{o(1)} time, 2^{O(b/√loglog b)}, for prime-field ECDLP, with
space 2^{O(b/(log b)^{1/4})} (subexponential space — larger than (b)).

## 4. Verdict

- **Asymptotically**: the goal is satisfied — p^{1/3+o(1)} time with p^{1/6+o(1)}
  space (m=6), and even subexponential time with polynomial space (BTN).
- **Practically**: not satisfied. Both results require doubly-exponential p
  (crossover log2 log2 p ≥ 4.4·10^7), so they do not touch any curve in use. The
  paper itself lists "a practical decomposition step" as open problem 2.

## 5. What would close the practical gap

1. A counting/contraction engine whose constant e_ℓ is small enough that
   L/m + log2 T_eng < L/2 at L = 256 — i.e. a polynomial-size network for the
   decomposition predicate (the c1 ≈ 1410/182/89 constants are the blockers).
2. Or a new tableless relation source with hit rate n^{-1/3} and p^{o(1)} space,
   evading the S·T² tradeoff — the high-additive-energy factor-base program.
   Measured status: coordinate FBs show no bias over coverage (2.1× = negation),
   so this has not been demonstrated.
