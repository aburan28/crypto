# Specialisation lemma + LFD route: design note (2026-12-01)

[pcc:unverified] **Kind.** desk note; statement and falsifier, no proof. **Card.**
`backlog/XP-20261201-specialisation-lemma-lfd`. **Source.** The workspace IC thesaurus,
`prime-field.md` open leads rank 2 and contrarian note 2: "The merged Lean LFD theorem bounds the
m = 2 normalized system only. KM3-SPEC-LADDER would lift it to all m: prove
`d_F(m) ≥ d_F(m−1, ρ)`. Add `--target-xr` to `pkm_tower_pilot`; KM3-LQR-CLOSURE."

## 1. The statement, and the ambiguity in ρ

The recorded statement is `d_F(m) ≥ d_F(m−1, ρ)` for the Kummer T₂ tower system at a fixed prime
and tower depth. `d_F` is the first-fall degree (last-fall degree) of the system; `ρ` is a
specialisation map. Two readings are consistent with the record and they are **not** the same
lemma:

- **(R1) Summand specialisation.** `ρ` sets the extra summand's coordinates to the identity
  (zero in the group law / the corresponding Kummer coordinate), so the `m`-fold system becomes
  the `(m−1)`-fold one. This is the reading that would lift the LFD bound to all `m`, and the one
  the "add `--target-xr`" action targets: it makes the target coordinate explicit so the
  specialised system is exactly the smaller tower.
- **(R2) Target specialisation.** `ρ` fixes the target `x_R`. That is a different map and does
  not reduce the arity; a lemma under this reading would not lift the arity bound.

The first step of the proof programme is to fix which reading the Lean development needs, in the
statement, before any proof work. This note assumes (R1) and flags (R2) as the alternative.

## 2. Why it would decide m = 8 (if it holds)

The merged Lean theorem gives `LFD > (k − 10)/14` at m = 2. If `d_F(m) ≥ d_F(m−1, ρ)` holds, the
same slope of about `1/14 ≈ 0.071` per tower bit propagates to all `m`; the thesaurus compares it
with `α*(m, 2)` at m = 6 (0.042) and m = 7 (0.050), where it would exceed the threshold, but not
with `α*(8, 1) = 0.156`. So the lemma alone decides m = 6 and 7 under w = 2 and leaves m = 8
dependent on the weight/`k` details — it is a route, not a verdict.

## 3. Falsifier (cheap, local)

Compute `d_F` for the tower systems at small cells and test the inequality directly:
`p = 40961` (or the next tower prime with `2^t | p−1`), `t = 2..5`, `m = 3..6`, target fixed.
`d_F` is the deficit-profile first-fall degree and the instrument from this session
(`examples/special_j_fall_degree.rs`) computes it from generators and a degree-bounded basis for
any system in `f4_fp`'s representation; the tower builder (`f4_fp_tower`,
`examples/pkm_symmetric_tower.rs`) must export its systems in that representation. A single cell
with `d_F(m) < d_F(m−1, ρ)` kills the route as stated; equality on every cell supports it and
makes the Lean statement worth attacking.

**Interface blocker (recorded):** the tower systems and the deficit instrument use different
polynomial representations today; exporting the tower generators into `f4_fp::Poly` (or porting
the instrument) is the concrete implementation step. `--target-xr` does not exist on
`pkm_tower_pilot` (only a `target_xr` function inside `examples/pkm_symmetric_tower.rs`), so the
protocol's first action is also unbuilt.

## 4. Lean obligations

[pcc:unverified] 1. Define `d_F` for the tower system at arity `m` in the Lean development, faithful to the
   deficit-profile definition (the existing theorem covers the normalized m = 2 system).
2. State the specialisation map `ρ` under (R1): the `m`-fold system with one summand at the
   identity equals the `(m−1)`-fold system.
3. Prove monotonicity of `d_F` under `ρ`; then instantiate the merged LFD bound at each `m`.
4. Check `#print axioms` and the proof gate, as for the existing theorem.

## 5. Status and next action

Proposed; no proof; the falsifier is not run. Next: decide (R1) vs (R2) in the statement, then
export one tower cell and run the deficit instrument on `(m, m−1)` pairs at `p = 40961`. A
counterexample is a result; an all-equal panel justifies the Lean work.
