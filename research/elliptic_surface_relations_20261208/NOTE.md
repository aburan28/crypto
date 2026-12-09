# Relation generation by specializing elliptic surfaces

## Evidence and scope

On the synthetic fiber y² = x³ + 7 over F_43 take P = (2,12) of order
31 and Q = (34,40) = [14]P. The scalar is a verification fixture. The
construction of the two-section family uses the point coordinates.

| Idea | Exact toy diagnostic |
| --- | --- |
| Generate identities among multiples of one section | Eight multiples and seven independent identities. An anchor fixes their logs. Zero rows involve Q. |
| Plant a collision between distinct sections | Across 41 smooth and two singular parameter values, the two sections agree only at parameter zero. This gives one auxiliary equality and zero target constraints. |
| Transfer short identities across fibers | Check [n]S = T for 1 <= n <= 8 on all 43 smooth fibers. Seven hits across six fibers, zero verified on the target. The bound excludes the fixture scalar 14. |

The planted family is y² = x³ + A(u)x + B(u), with S = (2,12),
R = (2+u, 12+cu), c = 22,
A = 24c + c²u - ((2+u)² + 2(2+u) + 4), B = 136 - 2A.
The transfer family has S = (2,12+u), T = (34,40). Solve
2A+B = (12+u)²-8 and 34A+B = 40²-34³ over F_43.
Smoothness is 4A³+27B² != 0. The seven (u,n) hits are
(3,3), (4,2), (20,4), (21,2), (21,8), (28,5), (41,4).
These deterministic counts came from affine chord-and-tangent arithmetic
and exhaustive enumeration of u. There is no timing or independent replay.

## Count constraints on the target

After verifying each point identity on the target fiber, write the equations
as A x + b k = c over F_r. Here x contains auxiliary logs, k is the target
log, and the constants include the anchored generator. For consistent data,
the equations determine k exactly when rank([A b]) - rank(A) = 1.
Indeed, a vector in the left nullspace of A pairs nontrivially with b
exactly when b is outside the column space of A. If b = A v, any scalar
shift in k can be absorbed by an opposite shift in x along v.

Take a fixed generic generating set for the section combinations. All
translated collision pairs with the same coefficient difference give the
same row in those coordinates. Count its contribution once. When a block
contains different coefficient lifts of the same geometric difference, first
reduce by the already known generic identities. This accounting applies to
the chosen representation and does not rule out additional relations in a
larger factor base.

A deterministic F_31 row-rank diagnostic gave the following results.
The first 30 rows were all the nonzero scalar multiples of (1,-1,0)
in the two auxiliary columns and one target column. Add (0,1,1) for
the target link and then (1,0,0) for the anchor.

| Test | Rows | Full rank | Auxiliary rank | Target increment |
| --- | ---: | ---: | ---: | ---: |
| One repeated relation | 30 | 1 | 1 | 0 |
| Add target link | 31 | 2 | 2 | 0 |
| Add auxiliary anchor | 32 | 3 | 2 | 1 |
| Target-only positive control | 1 | 1 | 0 | 1 |

This checks relation accounting independently of any assumption about
collision frequencies. It does not test a geometric target lift.

## Prior work and next comparison

[PR #6960](https://github.com/isogeny-labs/crypto/pull/6960) already locates
collisions through the tangent cone of a difference section on a rational
elliptic surface. Its native toy census reports large collision blocks on
selected fibers and chance-level mean joint-collision counts across fibers.
The proposed follow-up is to count distinct coefficient differences and
target rank increment, using the group-law collision list as a control.
A repeat of the pair census alone cannot establish target coverage.

The open geometric problem is a coordinate-driven target link on the
chosen fiber. A comparison needs a fixed family, held-out target points,
and a matched direct group-law control. Charge section construction,
difference presentation, unresolved differences, witness recovery,
elimination, memory, and target verification. Begin with the previously
enumerated fibers and treat the cost of constructing the target link as
open until there is an evaluator.

Background for specialization and the Mordell–Weil lattice.
[Schütt and Shioda, Elliptic Surfaces](https://arxiv.org/abs/0907.0298)
