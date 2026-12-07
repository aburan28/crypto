# m5 section identity proof map

The readable algebraic statements are in [README.md](README.md).
All variables in the proposed formal statements range over one arbitrary
commutative ring `K`. The curve equation, where used, is an explicit
hypothesis `s² = r³ − 3r + 40` in `K`. No finite-field cardinality,
target-outside-base, root-distinctness, or search assumption enters the
two division identities.

| Report statement | Intended Lean declaration and hypotheses | Status |
| --- | --- | --- |
| Generic division with remainder | `quintic_section_remainder (K) [CommRing K] (x r s b c u v : K)`: define `d`, `A`, `W`, `q₀,…,q₅` by the exact synthetic recurrence, then prove `W = (x-r) Q₅ + (s²-f(r))(ur+v)²` | Finite certificate `IDC1h0589a06c466fb314`; **no Lean source or checked proof** |
| Repeated-root specialization with remainder | `repeated_section_remainder (K) [CommRing K] (x r s w : K)`: `γ=s-r²`, `C₃=x³+(r-1)x²+(2γ+r(r-1))x+(3+r(2γ+r(r-1)))`, then prove `((x+w)(x²+γ))²-f(x)(x+w)² = (x-r)(x+w)²C₃+(x+w)²(s²-f(r))` | Finite certificate `IDC1h64a7c6f4abc6fc08`; **no Lean source or checked proof** |
| On-curve factorization | The two preceding theorems plus `hcurve : s²=f(r)` give zero remainders by substitution. For the repeated-root conclusion about the actual synthetic quintic, also prove its uniqueness as quotient by monic `X-r`, then `(X+w)² ∣ Q₅`. | Readable algebraic implication only; **not formally checked** |
| All-`B` support/degree lower bound and coordinate-search cost | Requires the Dickson recurrence, its reduction modulo the specialized quotient, a support theorem, and a priced algorithm. | Outside these certificates; **open** |

An elementary pointwise proof of the first two identities should be possible
by polynomial normalization (`ring`) once the definitions are provided; it
would cover exactly the displayed equalities over a commutative ring. The
synthetic-quotient and repeated-root bridge needs separate polynomial
definitions and a uniqueness lemma. A pointwise `ring` proof alone does not
prove the all-`B` bound or a coordinate search theorem.

The Lean attempt is blocked in this execution environment: `lean`, `lake`,
`elan`, and `lean4checker` are not installed; no `.lake`/Mathlib or
`crypto-lean` checkout is present. The repo pins Lean 4.35.0 in
`tools/lean/lean-toolchain`, but provides no local binary. AGENTS.md
requires running `lean-instance-gate` before a first Lean edit; its linked
`.agents/skills/lean-instance-gate/SKILL.md` is absent from this checkout
and the shared workspace. Consequently no Lean file was edited, no
`lake build`/axiom audit was claimed, and both certificate `proof` fields
remain `null`.
