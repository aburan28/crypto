# P-192 plane-quartic 2x factor-base expansion

## Result

The frozen expansion completed and passed its separate replay. Extending the
integer-abscissa range from `0 <= x < 10000` to `0 <= x < 20000` added 10,111
quartic points and 413 fully split vertical sections. Every one of the 413 new
principal divisor relations was zero in the actual Khuri--Makdisi Jacobian,
transported through the retained back map, and summed to zero in separate
OpenSSL `prime192v1` arithmetic. The 413 rows were independent: rank grew from
428 to 841, with left nullity zero.

The complete incremental nonvertical closure added nothing. The run compared
203,099,714 new-anchor/expanded-point pairs, found zero repeated slopes,
checked all 20,089 expanded-pool tangents and their restriction polynomials,
and found zero newly closed nonvertical sections. It did not rerun the
completed 49,770,220 old--old pair schedule. No dependency contained a target
coefficient because no dependency existed, so scalar recovery was not reached.

This is a measured finite result for the predeclared deterministic expansion.
It is not a statement about an asymptotic factor base, a structured nonlinear
family, or a stagewise large-prime tree.

## Transfer and exceptional representations

The retained typed construction is

```
F = phi o pi^* : E[r] -> J(C)(F_p)
B = pi_* o phi^vee : J(C)(F_p) -> E(F_p),
B F = [6] on E[r].
```

Because `r` is prime and `gcd(6,r)=1`, the retained transfer is injective on
the P-192 subgroup. The accepted predecessor path independently checked the
composition at infinity and in the old-shift, local-chart, repeated-support,
special Riemann--Roch and triple-pole representations; those checks live in
`nist_cover_three_tests_20261116/composition_verification_20261126` and are
charged in the retained 2,139.284-second path. This continuation does not
relabel those predecessor checks as new evidence.

For the enlarged pool, the producer evaluated the actual rational back map on
all 10,111 new points, checked the P-192 equation and order `r`, and constructed
the sparse transported rows. The separate worker re-evaluated all 9,978 old
and 10,111 new point images using its own polynomial representation, checked
the new images in OpenSSL, replayed all old and new row sums, and rechecked four
public `B F = [6]` companions. There were no new local-chart or infinity images.

## Relation construction

For every integer `x` in the frozen range, the producer computed
`gcd(C(x,Y), Y^p-Y)`, split its rational part and multiplied the roots back.
The first 9,978 points and 429 split fibres matched the accepted old input
exactly. The second block contained 10,111 points and 413 split fibres, giving
20,089 points and 842 split fibres in total.

With the accepted first split fibre `H_ref`, every new vertical section supplied

```
H_x - H_ref = div((X-x)/(X-x_ref)).
```

The producer represented `H_x + 2 H_ref` as a degree-12 effective divisor and
required its actual Khuri--Makdisi class to be zero. It then applied `B`,
canonicalized the P-192 images, constructed the sparse row and required its
elliptic sum to be infinity. All 413 relations passed.

The incremental line search scanned slopes from every new point to every
expanded point having a different abscissa. Any newly supported line with at
least three distinct support points must repeat a slope at a new anchor. All
tangents were also recomputed, including tangents at old points, so an old
tangent acquiring new support was not missed. Complete quartic restrictions,
multiplicities and factor products were checked before admission.

## Yield and independence

| Quantity | Measured value |
| --- | ---: |
| Old / new / expanded points | 9,978 / 10,111 / 20,089 |
| Old / new / expanded split fibres | 429 / 413 / 842 |
| Old / new / expanded projected columns | 9,977 / 10,111 / 20,088 |
| New vertical KM-zero checks | 413 |
| New-anchor comparisons | 203,099,714 |
| Repeated-slope hits / secant candidates | 0 / 0 |
| Tangents and restriction candidates | 20,089 |
| New closed nonvertical sections | 0 |
| Old rank | 428 |
| Expanded vertical rows / rank / nullity | 841 / 841 / 0 |
| Combined rows / rank / nullity | 841 / 841 / 0 |
| Vertical / nonvertical rank gain | 413 / 0 |
| Recovery | not reached: no genuine dependency |

The vertical yield was 413 relations from the 10,000 newly admitted
abscissae. Every row raised rank. The nonvertical yield was zero over the exact
incremental search domain, so it supplied neither dependencies nor target
recovery.

## Separate replay and controls

The checker used GMP field and polynomial routines independent of the
producer's field types. It verified the complete rational-root product for all
20,000 vertical restrictions, replayed all 20,089 point incidences, rebuilt all
203,099,714 new-anchor comparisons and all 20,089 tangents, and independently
recomputed rank 841 and nullity zero. OpenSSL 3.5.7 supplied the separate
P-192 group arithmetic.

Both workers passed seven controls: an injected collinear triple, an omitted
new-anchor comparison, a changed new point, a changed tangent, a missing
vertical multiplicity, a changed transported coefficient and a changed
dependency witness. The checker binds the producer's 413 Jacobian-zero checks;
it does not claim a second Khuri--Makdisi implementation. Accordingly the
evidence remains `[pcc:unverified]` and no signed independent verdict is
claimed.

## Cost ledger

The accepted continuation used one selected CPU, a 1 GiB per-worker virtual
memory limit, strict C++17 builds and fixed 7,200-second worker limits.

| Stage | Wall seconds | User seconds | System seconds | Peak RSS KiB |
| --- | ---: | ---: | ---: | ---: |
| Producer strict build | 19.776087011 | 18.079106 | 1.689279 | 460,100 |
| Checker strict build | 6.549677043 | 6.290481 | 0.246882 | 313,996 |
| Producer | 472.157332435 | 471.500265 | 0.269875 | 80,868 |
| Separate checker | 173.764881892 | 173.289019 | 0.240394 | 84,408 |
| **Accepted continuation** | **672.247978381** | **669.158871** | **2.446430** | **460,100 max** |

The producer's non-overlapping internal wall ledger is 471.843089 seconds:
86.764 seconds for both root blocks, 56.699 seconds for new map/subgroup work,
155.514 seconds for new vertical Jacobian and transport checks, 75.665 seconds
for incremental secants, and 96.304 seconds for candidate restrictions, with
the remaining setup, tangent, elimination and controls below one second each.

The retained accepted path is `2139.284 + 672.247978381 =
2811.531978381` seconds. The preserved PP v2/v3 exploration adds a separate
251.573196201 seconds, making 3063.105174582 seconds when that exploratory
program is also charged. The first attempted invocation stopped before output
creation, timing, compilation or arithmetic because of wrapper argument
resolution; it has no fabricated zero-cost receipt.

## Reproduction and evidence

From the repository root:

```sh
cd research/p192_quartic_base_expansion_20261129
accepted=../p192_quartic_transfer_scale_20261128/evidence/\
replay-20261128-v4/relations/result.json
./run.sh "$accepted" evidence/replay-20261129-v2
```

The final evidence directory is self-contained and records source/input/binary
hashes, commands, exits, wall/user/system time, peak RSS, raw result streams
and unchanged-byte checks. The producer and checker result SHA-256 values are
`fa81ad62ad411fa86ebf72ab545059e78f1416367b07be59f4dfca814f38499c`
and `eec792d83c97e31a9d776fd209bfe42367432af9a2acc2257dc875fd03e66fcb`.

Sources checked before selection were Diem, *On the discrete logarithm problem
for plane curves*, JTNB 24 (2012), Sections 1 and 3.2,
<https://doi.org/10.5802/jtnb.815>; the retained nonlinear-family study at
`nist_cover_three_tests_20261116/closed_rank_20261127`; and the prior fixed-base
and partial/large-prime reports. The KB service, repository KB wrapper, lead
atlas and Conductor were unavailable, as recorded in the session log.

The fixed-base line family is now closed at both the 9,978-point and 20,089-point
levels. A useful successor must again change the residual universe: for
example, a precommitted nonlinear family with a demonstrably confined residual
set, or a costed stagewise/large-prime expansion rather than more of this same
deterministic fixed-base schedule.
