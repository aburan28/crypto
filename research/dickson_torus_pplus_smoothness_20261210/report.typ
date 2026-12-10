#set page(paper: "a4", margin: 17mm)
#set text(size: 10.5pt)

= Dickson polynomials and norm-one-torus `p+1` smoothness

*PR:* https://github.com/isogeny-labs/crypto/pull/7630 \
*Status:* mathematical assessment and unrun protocol; `[pcc:unverified]`. Historical producer reports are untrusted and are not used as proof.

== Short answer

Smoothness of `p+1` does not by itself give a useful smoothness representation for a large-prime-order ECDLP subgroup. The norm-one torus `T_2(F_p)` is cyclic of order `p+1`, and Dickson polynomials represent traces of torus powers. Neither fact changes the prime order of the subgroup being solved.

#table(
  columns: (1.3fr, 2.7fr),
  inset: 6pt,
  [*Situation*], [*Consequence*],
  [Fully smooth elliptic group order], [Direct Pohlig–Hellman on E; no torus mechanism is needed],
  [Fully smooth torus with a certified MOV/Frey–Rück map], [A special embedding-degree-two applicability case, not generic prime-field smoothness],
  [`p+1=h*r` with large prime r], [The smooth cofactor is removed; the order-r DLP remains],
  [Dickson trace representation], [Possible arithmetic engineering only; sign recovery and full cold cost must be checked],
)

#figure(
  image("assessment.svg", width: 100%),
  caption: [Decision structure for the proposed use of p+1 smoothness.],
)

== Derivations, not inherited verdicts

The norm map `N:F_(p^2)* -> F_p*`, `N(z)=z^(p+1)`, is a surjective homomorphism. For a generator g of `F_(p^2)*`, `N(g)` has order p-1. Its kernel has `(p^2-1)/(p-1)=p+1` elements and is cyclic as a subgroup of a cyclic multiplicative group.

The Dickson identity `D_n(z+z^(-1),1)=z^n+z^(-n)` computes the trace of a torus power. On the norm-one torus, inversion is Frobenius. The trace identifies the result only up to inversion, so sign recovery is an explicit obligation; the exponent is not revealed.

MOV/Frey–Rück transfer into the norm-one torus requires an order-r subgroup with `r | p+1` and a certified pairing/map. If r also divides `#E(F_p)=p+1-t`, then r divides t. For nonzero t, Hasse gives `r <= |t| <= 2 sqrt(p)`. A cryptographically large r in this divisibility pattern therefore requires t=0, the supersingular `#E=p+1` case. If that order is fully smooth, direct Pohlig–Hellman applies; if it retains a large prime r, the same hard factor remains after transfer.

== Repository claims are quarantined

The reports listed in `SOURCES.md` claim a matched factor-base null, equal torus/split F4 degrees, full-box Laurent support, full-rank displacement operators and base-four circuit obstructions. None is assumed correct. None supports this assessment. They are used only to design independent replay and corruption controls.

== Discriminating protocol

`PROTOCOL.md` freezes direct-E Pohlig–Hellman, explicit-torus and Dickson-trace arms, matched rho for large-prime fixtures, and A/A plus corruption controls. Native code must independently compute curve orders, finite abelian group structure, factorizations, subgroup membership, maps and final scalars. Setup, factorization, pairing, transfer, sign recovery, misses, verification and memory are charged.

Positive research closure requires exact recovery and fully charged cold `C/R <= 0.90` against the best reference on three development sizes and a fresh holdout. A fully smooth toy success is only an applicability control. Failed order, factorization, map or sign controls are inconclusive; excessive construction or recovery cost is obstructed. No experiment has been run and no performance claim is made.
