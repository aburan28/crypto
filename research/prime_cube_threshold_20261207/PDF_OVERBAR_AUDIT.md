# Algebraic closures lost in PDF text extraction

An [Isogeny Labs obligation ledger](https://github.com/isogeny-labs/workspace/blob/59f228e2ccc3c504c9a12c15c948a5684c00a420/docs/notes/ordinary-one-third-gate-20261203/KAARELSON_M6_OBLIGATION_LEDGER.md)
reports two field-of-definition errors in the pinned Kaarelson v2 preprint.
Those reports do **not** match the rendered PDF. The PDF's text extraction
drops the overbars, so the visual source matters:

* Printed page 25 states Theorem S using `x_i ∈ K̄` and `y_i ∈ K̄`, not
  necessarily `K`. The standard summation-polynomial equivalence is over an
  algebraic closure, as in [a published formulation](https://eprint.iacr.org/2010/177.pdf#page=7).
* Printed page 26 states Lemma 5.5 with `E` and the transcendence-degree-one
  extension over `F̄_p`, and concludes `P ∈ E(F̄_p)`. The bars are present
  in the rendered statement, although they disappear in extracted text.

The ledger's example `E/F₅: y²=x³+1`, `x₁=x₂=x₃=1` does have
`f₃(1,1,1)=0` while `2` is not a square in `F₅`. It therefore refutes an
incorrect *base-field-only paraphrase*, but not the printed Theorem S: with
`u²=2` in `F₂₅`, the point `P=(1,u)` satisfies `3P=O`. Likewise,
`F₂₅(s)` is not an extension of `F̄₅`, so it is not an input to the printed
Lemma 5.5. Taking `F̄₅(s)` instead makes P a constant point in `E(F̄₅)`,
consistent with that lemma. The [finite arithmetic check](check_field_extension_control.py)
verifies the small example.

The inspected local PDF has SHA-256
`eacf5acb66cedbd7eb656580322c9770d72f47ad6d95412e3d4e5c87309f696d`,
matching the pinned upstream PDF. The visual comparison resolves these two
specific reported counterclaims; it does not independently prove the full
coverage theorem, validate every use of either result, or establish the
end-to-end algorithm or crossover.

## Scope of the lab-record correction

At workspace commit `adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519`, the same
base-field reading appears in the
[obligation ledger](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/KAARELSON_M6_OBLIGATION_LEDGER.md),
[A=0 coverage audit](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/KAARELSON_A0_COVERAGE_DEEP_AUDIT.md),
and [project overview](https://github.com/isogeny-labs/workspace/blob/adb8637f74ec8bf5f8ec8ef3b21eeff43fb51519/docs/notes/ordinary-one-third-gate-20261203/README.md).
Related scripts label the `F₅` example as a wording counterexample. The
finite arithmetic is correct, but it does not refute the actual closure-based
statement in the pinned PDF. These external files have not been modified.
Other conditional formal interfaces or mathematical checks in those records
are not invalidated merely by this source-reading correction.
