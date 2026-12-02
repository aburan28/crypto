# One-sided signed-ordinate pair lift: algebra and cost screen

Frozen 2026-11-29 before the finite checker. This is a deterministic public-toy identity check, not an F4 benchmark or relation-rank panel. [pcc:unverified]

## Source basis and equations

Sources checked: `research/pdp_auxiliary_geometry_20261129/RESULTS.md`, `research/projective_pairlift_f4_20261129/RESULTS.md`, `research/projective_pairlift_cap_20261129/RESULTS.md`, Petit–Kosters–Messeng PKC 2016 §§2–3 (https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf), and Joye, *Complete Addition Formulæ for Elliptic Curves* (https://marcjoye.github.io/techreps/complete.pdf). Semaev 2004 metadata was checked in the preceding geometry task; its PDF returned HTTP 403. The repository KB wrapper had no executable, and no KB MCP tool was loaded. No novelty claim is made.

Write `E:y²=f(x)=x³+ax+b`, `U=(u,v)` and `P=(x,y)`, with second leaf abscissa `z=x(U−P)`. On the open chart `u≠x`, check the three cubics

`v²=f(u),   y²=f(x),   (u−x)²(z+u+x)=(v+y)²`.

The affine cubic is denominator-cleared and must **not** be used unconditionally. On the collision chart `u=x`, check separately: if `y=−v` and `v≠0`, then `U−P=2U` and

`4v² z=(3u²+a)²−8uv²`.

If `u=x,y=v,v≠0`, then `U−P=O` and no finite `z` is allowed. If `v=0`, either sign is the same, `U−P=O`, and no finite `z` is allowed. For the identity output `U=O`, the leaf abscissas must agree: `z=x`, with opposite leaf signs. These are disjoint charts for finite leaves. Check the union against exact elliptic addition.

## Fixed deterministic check

- Enumerate every point of `E/F_101: y²=x³+2x+3`, verify nonsingularity and the finite 2-torsion point `T=(-1,0)`.
- For every finite `U,P`, enumerate every `z∈F_101`. Evaluate the raw cubic and the charted predicate separately; compare the charted predicate to `U−P` having finite abscissa `z`. Count raw-cubic false positives by collision type. Also check the duplication identity whenever `u=x,y=−v,v≠0`.
- For every finite `P`, check the identity-output predicate `z=x(P)` against `O−P`. No random streams, target selection, retries, or solver calls. Preserve script, JSON counts, initial failures, and hashes. Exit nonzero on a charted-predicate mismatch.

## Admission gate

After the identity check, state the exact free-variable count and degree profile for lifting only one pair of the balanced `m=4` system, including any inverse variable needed to enforce `u≠x`. Price every chart and the explicit cold factor-base rebuild. Admit an F4 screen only if the full presentation can recover all signed relations without enumerating a growing exceptional set and a plausible path to `p^{o(1)}` per-attempt cost is specified. A finite degree reduction alone is insufficient.
