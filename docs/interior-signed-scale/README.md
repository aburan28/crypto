# Localization of both layers at positive scale

Fix any intact coordinate face of the punctured cube. Suppose the
seven marginals are positive, the law passes at **H=1.998056**,
and the off-face mass satisfies **0<U≤5·10⁻⁷**. Normalize the
four face masses h and the three off-face masses l separately.
Then

* .018 < h_i < .65 for each face site,
* l₄ > .075, l₅ > .064, l₆ > .011, after ordering the outer
  vertices so l₅≥l₆. Site 4 is the right angle.

The parameter window below is stronger than these individual bounds.
There is also an exact signed identity limiting the aggregate
face equation error to less than 2.6·10⁻¹³ in this range.

This is a necessary condition over a scale interval more than
500 times as large as the exclusion interval of
[#8455](https://github.com/isogeny-labs/crypto/pull/8455).
It does **not** exclude all laws in the new interval. Whether an
interior law can attain the smaller boundary minimum is open.

## Notation and aggregate cancellation

Permute bits so the face is A={0,1,2,3} and J={4,5,6} is the
other layer. For the symmetric probability table q let m be its
marginals, s_w the sum on real bit difference w=j−i, and
z_ij=q_ij²/(m_i m_j s_w) with zero cost for absent cells.
Row and directed label sums of z are bounded by H, and

    Σ_i z_ii/(1−Σ_j z_ij²/(2H²)) ≤ H.

Here m_i=(1−U)h_i on A and m_j=U l_j on J. On each horizontal
label w write p_w,r_w for the masses from A×A and J×J. Define

    A_w = Σ_(A×A,w) √(h_i h_j z_ij) = p_w/((1−U)√s_w),
    B_w = Σ_(J×J,w) √(l_i l_j z_ij) = r_w/(U√s_w).

Missing labels contribute zero. The signed dependence in
[initial.md](initial.md) has a simple aggregate consequence:

    (1−U)²(‖A‖²−1) = U²(‖B‖²−1).

Indeed (p_w²−r_w²)/s_w=p_w−r_w. Their sum is 1−2U since the
two cross totals coincide. By label Cauchy, ‖B‖²≤H Σ_jk l_j l_k
=H<2. Thus |‖A‖²−1|≤(U/(1−U))². This identity holds at every
positive scale and is independent of the numerical cover.

## Controlling singular ratios

Use the charts of [#8308](https://github.com/isogeny-labs/crypto/pull/8308).
First swap low bits to order the outer light masses. Reindex the
heavy sites by a common XOR shift. In the pairs 01,23 take the
first pair to have the larger small-to-large ratio, and site
0 to be its larger member. The unnormalized heavy weights are

    n=(p,pt²,1−p,(1−p)t²w²),     h=n/S,    S=Σ n_i,

allowing the last two entries to be exchanged. Call the index
of the last weight after this exchange j. The two larger members
are called anchors. All p,t,w lie in [0,1] and 1≤S≤2.
Write x for the light mass square roots divided by their sum.

Let u=5·10⁻⁷ and a=(10⁻⁵−u)/2. Both original anchor masses
and t² exceed a. Indeed the mass of either pair exceeds 2a
by [#8452](https://github.com/isogeny-labs/crypto/pull/8452)
applied to the other pair. The two smaller members together
also exceed 2a, yet their sum is at most t².

For **either** original anchor mass m we have

    m t² > 8.9·10⁻¹⁰.

For m≥.00019 use t²>a. Otherwise, excluding the opposite
anchor leaves more than .0004 by #8452 and at most 2m+t²+u.
The concave function m(.0004−u−2m) exceeds the claimed bound
at both endpoints of [a,.00019]. This gives the floor even
when p or t is near zero. It bounds m_j/w², not m_j itself.

## One-sided tests on a box

Use the seven boundary row outputs F of #8455 evaluated at the
actual h,l,z. These are the right sides of #8308 (2),(3)
before multiplying by the positive row factors. For clarity,
keep within-layer cells with factor p_w/s_w, keep cross cells
only in light rows, and let e_i be the resulting loss of row i.
Then

    F_i=(m_i−e_i)/(1−U)² on A,    F_k=(m_k−e_k)/(U(1−U)) on J,
    e_i≤√(6m_i) U on A,          e_k≤2U m_k on J.

These formulas from #8455 only need the row and label bounds at
two. In particular the light left sides can be multiplied by
.999999. The heavy deficit relative to h_i is at most
1.25·10⁻⁶/√m_i.

On a box with lower endpoints P,T,W and upper p endpoint P',
use base=max(4.7·10⁻⁶,.499 P) for the first anchor and replace
P by 1−P' for the other. For a smaller member replace its
anchor base by

    max(8.9·10⁻¹⁰, base·max(4.7·10⁻⁶,T²)).

This is a lower bound on the mass except at j where it bounds m_j/w²
from below. Set L=1.25·10⁻⁶/√base separately for each row.
Multiply each ordinary corrected heavy left side by 1−L.
When T,W≥1/4, row j is divided by w and uses 1−L/W.
All factors are positive. When either ratio may be small,
the undivided left side of row j is wS. Subtract **2L** from
its corrected constant, because wS·L/w≤2L. This last step
keeps the estimate finite with no lower bound on w.

## Certificate and conversion

The checker adapts #8455 and uses the full ordered light triangle
and all eight heavy charts. A region can be skipped only inside

    1/4≤p≤3/4,   t≥5/8,   w≥1/2,
    13/64≤x₄≤5/8,   x₅≤21/32,   x₆≥5/64.

All tests use dyadic thresholds. The box factors above are fixed
across corners. Thus the corrected interpolation of #8308 still
bounds the expected left-minus-right residual above by zero.
The multiplicative corrections are nonnegative and the additive
one is constant. At each of the 24 corners a common nonnegative
combination of the seven residuals must be strictly positive,
certified using the independent padded integer comparison of
#8308 on cost inequalities. Those constraints use only the row,
label and circle tests, nonnegative squares and geometric means.
The search dictionary is never the acceptance test.

As in #8455 use nearest binary64 without contraction. The extra
base calculation has positive products, exact dyadic endpoints,
maxima, a square root and a division. Even 30 unit roundoffs
in relative error on L change a corrected constant by less
than 10⁻¹³ since L<.043, W≥.25 when dividing, and S≤2.
The five-unit padding at scale 10⁹ covers this and the #8308
coefficient bounds. The branch for the direct interpolation
audit disables relaxation to check the underlying identities.

The heavy mass conversions follow by testing n_i−.018S and
.65S−n_i at all eight corners in p,t²,w² by separate affinity.
Also x₅≥3/16 and Σx_k²≤(21/32)²+(11/32)² by concentration
under the cap. Substitute in l_k=x_k²/Σx_i².

Run `sh replay.sh` with GNU C++17 and GMP on x86-64 Linux.
The independent rational audit checks the singular ratio bounds,
mass conversions and signed identity, including 128 dense and
sparse table fixtures. The native cover includes 2,048 label
and interpolation checks. Every split requires both children.
