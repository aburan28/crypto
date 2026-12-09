# P-192 quadratic-contact conic protocol — 8 December 2026

## Question and stopping rule

Test whether Frobenius-stable first-order contact makes nonlinear plane-quartic
sections reuse rational and degree-two residual places more effectively than a
matched noncontact construction. This is not another member of the completed
fixed-base line schedule, and it does not extend the prior five-rational-anchor
conic schedule.

The scientific run is activated only if the independently replayed 225-fiber
census contains at least two degree-two places, as required by the matched
two-place arm. If it contains fewer than two, record the paired family as
inapplicable. Do not substitute a rational anchor or select a place after
observing residuals. If admission, checkpoint, or census replay fails, stop
without a scientific output.

## Frozen inputs

- P-192 field
  `6277101735386680763835789423207666416083908700390324961279`.
- Prime subgroup order
  `6277101735386680763835789423176059013767194773182842284081`.
- Accepted quartic relation input SHA-256
  `2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500`.
- Quartic model SHA-256
  `38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540`.
- Back-map SHA-256
  `72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129`.
- Complete-fiber census: exactly the deterministic 225-column payload produced
  and separately replayed by `p192_quartic_fiber_degree2_20261130`. Its result
  hash is unknown until the admitted run and must be inserted before the
  scientific checkpoint is complete.

The retained transfer is

```text
F = phi o pi^* : E[r] -> J(C)(F_p)
B = pi_* o phi^vee : J(C)(F_p) -> E(F_p)
B F = [6].
```

The scientific checker must replay the four public composition companions and
the retained infinity, local-chart, old-shift, repeated-support, RR-dimension,
and triple-pole cases before accepting any new relation.

## Contact arm

Let `Z=(u(x), y-v(x))` be a canonical irreducible degree-two census place. For
a conic

```text
N = a x^2 + b xy + c y^2 + d x + e y + f,
```

impose both congruences

```text
N(x,v(x)) = 0 mod u,
F_y N_x - F_x N_y = 0 mod u.
```

Each congruence contributes two base-field rows. Require the resulting `4 x 6`
matrix to have rank four, canonically row-reduce it, and use its two-dimensional
kernel as a projective pencil. Reject rank drops, singular members, the current
elimination chart `c=0`, nonunit residual `y` recovery, nonsquarefree residuals,
and all exceptional cases; count every rejection.

For a proper member, exact elimination must give

```text
C . N = 2 Z + R_N,       deg(R_N) = 4.
```

Admit only squarefree residual patterns `1+1+1+1`, `1+1+2`, and `2+2`.
Every factor is stored as the canonical closed-place key `u|v`; degree-two
factors are checked at both Frobenius conjugates.

## Matched noncontact arm

For the frozen cyclic ordered pair

```text
(Z_i, Z_((i+1) mod m)),
```

impose conic incidence at both degree-two places. These are also four
base-field constraints and therefore give a matched projective pencil when the
rank is four. A proper member has

```text
C . N = Z_i + Z_j + R_N,       deg(R_N) = 4.
```

Use the same member count, hash-to-field construction, conic normalization,
factorization patterns, exceptional rejections, KM path, transport path, and
cost accounting as the contact arm. No pair may be chosen using residual data.

## Deterministic schedule

Each arm has exactly 4,096 raw ordinals. For `m` census places, contact ordinal
`a` uses place `a mod m`; the noncontact arm uses the frozen cyclic pair above. Local
ordinal zero selects the infinity basis member. Every other scalar is SHA-256
of the protocol domain, complete place/pair key, and local ordinal, interpreted
big-endian and reduced modulo `p`.

The first admitted member of every pencil is its reference. Preserve both the
full conic row and every later reference-cancelled residual row. Do not stop
early after reaching a favorable yield.

## Required arithmetic checks

For every admitted section:

1. multiply the known factor and residual quartic back to the complete
   degree-eight intersection resultant;
2. check every rational point and both conjugates of every quadratic place on
   the actual quartic and conic;
3. build `D_N + H_aux` as a degree-12 effective divisor and check
   `D_N - 2 H_ref = 0` with the actual Khuri--Makdisi Jacobian;
4. evaluate the retained back map at all residual places, including local and
   infinity charts, and check subgroup membership;
5. verify independently on P-192

   ```text
   contact:     2 Tr(B(Z)) + Tr(B(R_N)) - 2 B(H_ref) = O,
   noncontact:  Tr(B(Z_i)) + Tr(B(Z_j)) + Tr(B(R_N))
                - 2 B(H_ref) = O;
   ```

6. use the census identity `Tr(B(Z))=[2]Q` as an independently replayed input,
   never as a replacement for evaluating both conjugates.

The separate checker must reconstruct the constraints, pencil member,
resultant, factorization, trace images, sparse rows, ranks, nullspaces, and all
dependency products without importing producer polynomial or elliptic code. It
binds, but does not duplicate, the producer's KM zero outcomes.

## Measurements and decision rule

Report both arms separately and pooled:

- raw ordinals and every rejection class;
- admitted pattern counts and yield;
- distinct, repeated, private, rational, and degree-two residual places;
- projected-image collisions and exceptional map charts;
- hypergraph components, peel rounds, 2-core vertices/edges, and coefficient-
  aware left nullity;
- full-row, reference-difference, combined, and dependency rank/nullity;
- actual KM, conjugate-map, subgroup, OpenSSL relation, and composition checks;
- build, setup, constraint, elimination, factorization, KM, map, sparse
  elimination, checker, deterministic replay, failed work, bytes, and peak RSS;
- all retained predecessor costs, charged once and shown separately.

The contact arm is useful at this bounded scope only if it produces a strictly
higher replayed 2-core edge count or nonzero dependency rank than the matched
noncontact arm without worse total wall time per dependency. Otherwise record
the bounded result as negative. Neither outcome is a complete ECDLP, target
recovery, asymptotic improvement, or PCC claim. [pcc:unverified]

## Sources and predecessor evidence

- Claus Diem, *On the discrete logarithm problem for plane curves*, JTNB 24
  (2012), Sections 3.1--3.3, <https://doi.org/10.5802/jtnb.815>. The staged
  factor-base/tree construction requires coefficient-bearing labels and does
  not turn unrelated private residuals into cycles.
- `research/p192_quartic_conic_expansion_20261129`: 512 replayed nonlinear
  rows, rank 512, but all 1,536 residual columns private.
- `research/p192_quartic_base_expansion_20261129`: 413 new vertical rows and no
  newly closed nonvertical row over the bounded 2x base.
- `research/p192_quartic_fiber_degree2_20261130`: frozen census, conjugate-map,
  trace, and successor contracts.
