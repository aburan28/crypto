# Transport of second pairing entries through Selmer groups

[SelmerComparison.lean](SelmerComparison.lean) constructs the Comparison
used by the [two-level count](../two-level/README.md). The construction
works with classes. It never chooses equal cochain representatives.
It derives the norm lifts, their pairing value and the diagonal adjoint
identity. The hypotheses on the Selmer diagram itself are explicit.
The application over Q below is a paper argument for review. [pcc:unverified]

## The comparison

Write W and F for groups at levels 2 and 4. In each row let i be
inclusion on coefficients and r reduction by multiplication by two.
Use the pairing C on F × W with values in the order-two part of Q/Z,
identified with bits. The first pairing on W is C(i·,·). The second
pairing on the first radical takes the value C(a,y) when r(a)=x.
For well-definedness, changing a by i(w) adds the first pairing
with y, which vanishes. This explanation uses exactness downstairs.
The Lean argument only needs the chosen representations of the two
entries, including lifts of y on both sides.

At a vertex v and its translate v+h, the two downstairs rows have
the same W. Denote the maps to the upstairs group at level 4 by f,g.
Both reduce to the same diagonal j at level 2. If a,a′ lift x, then

    r_up(f(a)+g(a′)) = j(x)+j(x) = 0.

Exactness supplies b with i_up(b)=f(a)+g(a′). Apply the projection
dual to f. It kills g, composes with f as multiplication by two and
takes i_up(b) to i(norm b). Thus i(norm b)=i(x). Injectivity of i is
essential to this deduction. Repeat with y to obtain c. Now naturality
on each summand gives

    C_up(i_up(b),c) = C_left(a,y)+C_right(a′,y).

This sum is the difference of the second entries in characteristic two.
Naturality at i(w) also gives the diagonal adjoint identity used to
change representatives. The argument applies individually at each v.
No compatibility of the chosen level-four lifts across v is assumed.
[pcc:unverified]

## Inputs over Q and their status

Use the [block hypotheses](../finite-recurrence/README.md#1-the-proposed-finite-result)
and let v,h range over the kernel of the combined first variation.
For one curve let D be its twist at v and D′ its twist at v+h.
Take B to be the restriction of D after adjoining the square root of
the h-product. Use the split quadratic algebra at h=0.

1. Over a splitting field f and g are the columns (1,1) and (1,−1),
   with the twist identification on the second source. Exchange of
   factors negates the second column. Under the product polarization
   the transpose projections are the adjoints. Multiplying the arrays
   gives the zero cross term and the two diagonal doubles. Both
   projections reduce to the norm on two-torsion. Compare
   [Morgan–Paterson, Definition 4.16 and Remark 4.21](https://arxiv.org/pdf/2011.04374#page=13).
2. For C use the Selmer pairing for the sequence with kernel at 2,
   middle at 8 and quotient at 4. The needed naturality is
   [Morgan–Smith, Theorem 1.3(ii) and Example 1.4](https://arxiv.org/pdf/2103.08530#page=5).
   Apply the morphism of sequences induced by each column, with
   the dual map on the kernel. Restriction along i recovers the
   first pairing by the inclusions of the 2,4,2 sequence into the
   2,8,4 sequence. The kernel statement for the first pairing
   supplies the lifts from its radical. These facts do not require
   finiteness of the whole Tate–Shafarevich group.
3. For injectivity downstairs use the long exact sequence of
   0 → D[2] → D[4] → D[2] → 0. The preceding invariants vanish
   since the mod-two action is full S₃. For the upstairs row the
   same sequence for B gives exactness at H¹(B[4]). A preimage at
   level 2 satisfies the local conditions because its image in each
   H¹(Q_v,B) equals that of the level-four class. This supplies the
   first instance of Cut. No upstairs injectivity is required.
4. For the other Cut use 0 → D[2] → B[2] → D[2] → 0 with diagonal
   and norm. At places in Σ the extension splits, so either projection
   detects the Kummer condition. At the exceptional inert primes the
   downstairs H¹ vanishes. At other finite places both modules are
   unramified and inertia acts trivially, so the diagonal injection
   detects vanishing on inertia. This gives the proposed local
   reflection for the norm kernel. See the
   [local argument](../inert-tower/README.md#2-the-quadratic-step).
5. The common mod-two spaces, constancy of the downstairs first form
   and affine variation of the upstairs first form still have to be
   supplied. In particular the [cochain argument](../finite-recurrence/README.md#2-arithmetic-inputs-for-the-selection-rules)
   must cover ramification shared by h and v. The diagram does not
   establish affine variation.

## Verification record

All declarations below are in EllipticRank.SelmerComparison in
[the Lean file](SelmerComparison.lean). The [audit](verification.log)
checks the following consequences and definitions under their inputs.

| Declaration | Scope |
|---|---|
| restrictExact | Ambient exactness and reflection of local conditions in Cut give exactness on the subgroups. |
| combined | Square gives the upstairs lift and recovers its norm. |
| represents | Definition recording a level-four representative and its value. |
| transport | Two representatives and lifts of y give the difference identity. |
| adjoint | Naturality and compatibility of inclusion give the first adjoint identity. |
| comparison | Family supplies the remaining inputs to construct TwoLevel.Comparison. |
| count | For b entries satisfying Family in every direction, the number of matches is at least the first kernel size divided by 4^b. |

[Native checks](controls.c) use downstairs F=(Z/4)² and upstairs
F=(Z/4)² × (Z/2)². With bars denoting reduction, use f(a)=(a,0),
g(a)=(a,ā), and back(u,v)=2(ū+v) using the inclusion of bits into
order-four coordinates. The two downstairs second coefficients are
e and 1−e. Upstairs pair (u,v) with the norm coordinate by the binary
alternating form applied to eū+v. This is a test of the transport
identities only. The model includes no Galois action.

All 8,192 evaluations agreed. The 192 pairs with distinct reductions
failed the lift test. Omitting the second coordinate in back caused
12 cross failures and 48 norm errors. Removing the right contribution
changed 1,536 evaluations. The checks leave construction of the
arithmetic diagram in Lean and uniform rank over Q open. [pcc:unverified]

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
