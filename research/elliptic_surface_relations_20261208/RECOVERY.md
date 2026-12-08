# Marked-pencil target recovery and matched control

This study continues [PR #7289](https://github.com/isogeny-labs/crypto/pull/7289).
It uses the two archived seeds and eight toy curves from
[PR #6960](https://github.com/isogeny-labs/crypto/pull/6960). The related
[batch benchmark](https://github.com/isogeny-labs/crypto/pull/7291) measured
specialization root enumeration for already selected witnesses.

## Construction and checks

Fix the first six archived base points and the identity. Mark the target
Q and the residual R = −Q − sum of the six fixed points. Admit the target
when the nine points are distinct and no triple sums to zero. Enumerate
the same 26,640 nonzero classes through height 8.

For a class with moving multiplicities m_Q and m_R, substitute the residual
to obtain a point equation [b]Q = C with b = m_Q − m_R. Construct C from
the six anchor coordinates. Keep all matching positive and negative
coefficient rows. Also retain target-independent classes that vanish.
Only the first anchor P has a supplied scalar, equal to one by definition.
Affine point coordinates are input to the lookup. An enumerated toy group
table supplies and grades the cohort.

After eliminating the other five anchor logs over the prime subgroup
order, a target pivot determines the scalar. Every recovered scalar
matched the independently enumerated point [k]P.

## Height-8 result

| Seed | Field prime | Group order | Admitted | Witness found | Scalar recovered | Target-free rank |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20261205 | 1021 | 1063 | 1006 | 1006 | 501 | 2 |
| 20261205 | 2039 | 2113 | 2056 | 2054 | 21 | 1 |
| 20261205 | 4093 | 4021 | 3964 | 3602 | 8 | 0 |
| 20261205 | 8191 | 8167 | 8110 | 5020 | 4 | 1 |
| 20261206 | 1021 | 971 | 914 | 914 | 534 | 2 |
| 20261206 | 2039 | 2111 | 2054 | 2048 | 20 | 1 |
| 20261206 | 4093 | 4093 | 4036 | 3760 | 4 | 0 |
| 20261206 | 8191 | 8147 | 8090 | 5494 | 4 | 0 |

The marked-pencil lookup found target-bearing rows for 23,898 admitted
instances and the resulting systems determined 1,096 scalars. The fixed
target-free rows had rank at most two against five unknown anchor logs.
On the largest fibers the presence of a target row rarely gave a target
pivot after eliminating those logs.

## Cost comparison

The recovery lookup used 158,111–158,223 nontrivial point additions per
curve to build the class constants. It retained 19,530–19,536 rows.
Those setup counts exclude class enumeration, dictionary overhead and
finite-field elimination.

The baby-step giant-step control used the same generator and the exact
same admitted targets. It recovered all of them, with 31–90 setup
additions and 14.76–44.38 mean online giant additions per target. These
operation counts exclude dictionary overhead and output verification
for both arms. They give no timing or scaling result.

The private research records are
`EXP-SURFACE-MARKED-COORDINATE-RECOVERY-20261208` and
`EXP-SURFACE-MARKED-BSGS-CONTROL-20261208`.
