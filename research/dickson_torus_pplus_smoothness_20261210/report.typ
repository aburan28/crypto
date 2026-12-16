#set page(paper: "a4", margin: 17mm)
#set text(size: 10.5pt)

= Dickson/norm-one-torus selectors for prime-field factor-base smoothness

*PR:* https://github.com/isogeny-labs/crypto/pull/7630 \
*Status:* mathematical assessment and unrun protocol; `[pcc:unverified]`. Historical producer reports are untrusted and are not used as proof. Group-order smoothness, Pohlig–Hellman and pairing transfers are outside scope.

== On-topic question

The norm-one torus is `T_2(F_p)={z in F_(p^2)*:z^(p+1)=1}`. Dickson polynomials satisfy `D_n(z+z^(-1),1)=z^n+z^(-n)`, so a torus element has an x-only trace coordinate shared by z and its inverse.

The index-calculus question is whether this selector supplies a cheap partial section `s(Q)=(P_1,...,P_m)` with every P_i in the factor base and `sum P_i=Q`, useful density, sufficient independent relation rank and lower fully charged cost than an equal-cardinality ordinary base. Arithmetic smoothness of the integer p+1 is not this factor-base notion.

#figure(
  image("assessment.svg", width: 100%),
  caption: [Four possible torus contributions and their common acceptance boundary.],
)

== Possible mechanisms and obstructions

*Structured base.* Torus traces give an algebraic set with inversion pairing. Equal cardinality alone implies no advantage; checked relation yield and rank must change or the base equations must help the solver.

*Binomial-specialized elimination.* Substituting `x_i=z_i+z_i^(-1)` into Semaev gives a Laurent system. Certified conditions `z_i^(2n)+1=0` may support a special resultant or subresultant circuit. A nonzero output must certify a finite miss; a zero must descend to an exact signed tuple.

*Orbit compression.* Inversion and pair swap can reduce a root grid or coefficient table. Work, retained width and witness state are all charged.

*Displacement structure.* Toeplitz/Hankel/displacement generators could reduce a second elimination only if their exact rank and recovery recurrence support it. The Dickson name alone supplies no low-rank conclusion.

Trace compression does not supply a general trace-only group law. Sign and lift choices needed for witness recovery are explicit costs.

== Historical claims are quarantined

The reports listed in `SOURCES.md` claim a matched factor-base null, equal torus/split F4 degrees, full-box Laurent support, full-rank displacement operators and base-four circuit obstructions. None is assumed correct. None supports a positive or negative conclusion here. They are used only to design independent replay and corruption controls.

== Discriminating protocol

`PROTOCOL.md` freezes public Mersenne-prime smoke, development and holdout cases. Native code independently computes curves, subgroups, generators, equal-cardinality bases, torus root grids, polynomials, matrices, relations and reference outputs. The arms are an ordinary-base solver, the same solver on a torus base, a binomial-specialized eliminator and an orbit/displacement variant.

Every returned tuple is checked by exact curve arithmetic; every smoke miss is checked by direct enumeration. Setup, elimination, root/gcd recovery, signs/lifts, misses, verification and memory are charged. Cold one-target counted cost is primary.

Positive closure is scoped to the frozen fixtures, implementation and cost model and requires exact nontrivial relations or finite misses, sufficient rank and fully charged `C/R <= 0.90` on three development sizes and the fresh holdout. A selector or support plot alone is not positive. A partial cost already above the complete reference is negative, not obstructed. Missing witness/miss certification is obstructed; failed controls or resource exhaustion are inconclusive. No experiment or performance claim is made.
