# Selected-section formalization map

The executable selected-section control introduces a new coefficient derivation.
The feasible Lean result here is the coefficient-solving step, not the full
geometric theorem. All geometric and experimental statements remain
`[pcc:unverified]`.

## Lean instance gate: six fields

1. **Structure above.** `Field K`, with its inherited addition, subtraction,
   multiplication, division and natural-number powers. The coefficients
   `alpha,beta,u,v,xR,r` range over `K`; `r` and `2` are nonzero.
2. **Theorem used as stated.** Field inverse/cancellation laws through
   `field_simp`, followed by polynomial arithmetic over `K`. No elliptic-curve,
   generalized-Jacobian or Miller theorem is claimed from Mathlib. The generic
   coefficient equations are the task because no existing selected-section
   theorem supplies them.
3. **Object as an instance.** `alpha,beta` are the first two normalized Miller
   jet coefficients; `u,v` are coefficients of
   `h=x^2+u*x+v*y+w`; `xR=x(-T)`; `r` is the subgroup order cast into `K`.
4. **Assembly probe.** `SelectedSection.selected_u` assumes exactly the two
   scalar coefficient equations emitted by the Rust `Jet` replay and returns the
   implemented formulas. `selected_v` is the first equation as a separate
   component. The probe is compiled by Lake and audited by the proof gate.
5. **Missing components only.** Expansion of the truncated jet power from its
   polynomial definition, the divisor identity for `(h/V)^r*f_{r,T}`, the
   generalized-Jacobian rigidification argument and correctness of the Miller
   recurrence are not formalized. Those obligations remain open; the native F5
   controls are evidence about the implementation, not Lean proofs.
6. **Inheritance table.** All scalar `+`, `-`, `*`, `/` and `^` operations are
   inherited from `Field K` (`rfl`). The proof introduces no new algebraic
   structure or curve-specific copies.

## Statement table and proof chain

| Statement | Kind | Owner module | Hypotheses |
| --- | --- | --- | --- |
| `selected_v` | coefficient-solving component | `SelectedSection` | `r*v+alpha=0`, `r≠0` |
| `selected_u` | endpoint | `SelectedSection` | both coefficient equations, `r≠0`, `2≠0` |

The proof first solves `r*v+alpha=0` as `v=-alpha/r`. It then substitutes this
into
`r*(u+xR)+r*v*alpha+r*(r-1)/2*v^2+beta=0` and solves
`u=-xR-beta/r+(r+1)/(2*r^2)*alpha^2`. `[pcc:unverified]`

## Fidelity table

| Written claim | Lean theorem | Weaker or different in Lean | Receipt |
| --- | --- | --- | --- |
| The implemented selected coefficients satisfy the two local-frame equations | `SelectedSection.selected_v`, `SelectedSection.selected_u` | The equations are hypotheses; jet-power extraction and all geometry are outside Lean | `PASS 2 thm 0 trusted`; `#print axioms` reports only the standard axioms |

The pinned toolchain is `leanprover/lean4:v4.35.0`; Mathlib is pinned at
`56a005855ea17e0b0958f73ec801ae140b0a1679`. No `native_decide`, custom axiom or
limit override is used. No upstream crypto-lean candidate is added by this
partial coefficient proof; a generic truncated-jet expansion theorem would be
the appropriate future upstream component.

## Verification receipt

```text
$ lake env lean SelectedSection.lean
'PrimeLeadSelectedSection.selected_v' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrimeLeadSelectedSection.selected_u' depends on axioms: [propext, Classical.choice, Quot.sound]

$ tools/lean/proof-gate.sh --out /tmp/opencode/prime-lead-lean-receipts research/prime_field_new_leads_execution_20261210/lean
PASS                      2 thm   0 trusted  research/prime_field_new_leads_execution_20261210/lean
```

This is a producer-side build and axiom receipt, not independent verification or
a PCC standing. `[pcc:unverified]`

The native identity certificate `IDC1h4b91c5b1498252e0` covers the substituted
second coefficient equation with 32 issued points and 16 independent replay
points. It points to the Lean source above. The first issuer attempt rejected an
expression that omitted the original `2*r^3*xR` term; that failed certificate
was not retained. The corrected certificate is `identity-certificate.json`.
