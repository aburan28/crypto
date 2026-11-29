# M61 five-sum grid: bounded locator study

## Question and cost target

On $E:y^2=x^3-3x+40$ over $p=2^{61}-1$, can an exact locator answer
the $O(B^2)$ residuals arising from $K=\Theta(B)$ six-point relation
targets and $B$ choices of a first column, recovering five distinct
remaining columns while excluding the first? The finite twist certificate
in [the preceding study](../m61_interval_locator_20261129/REPORT.md)
allows the full interval polynomial as a *candidate-set input* for
five-leaf nonzero rational targets at $X\le5000$. It does not evaluate
the five-sum predicate.

At $B=\Theta(p^{1/6})$, the proposed $\widetilde O(p^{1/3})$ full run
requires $\widetilde O(B^2)$ total setup, successful and failed queries,
witness recovery, sparse relation linear algebra, and target descent.
Every sampled relation target must be constructed from public point
coordinates and recorded random coefficients; the locator must not see a
hidden target scalar. Independent row rank and the target's augmented
rank must be checked. Charge all seven cofactor shifts if used. Compare
complete measured runs with same-target rho before any speed claim.

## Prior work and scope

[Semaev (2004)](https://eprint.iacr.org/2004/031.pdf) defines summation
polynomials over the algebraic closure and makes the bounded-root solver
an explicit missing ingredient. [Petit, Kosters and Messeng (2016)](https://www.iacr.org/archive/pkc2016/96140156/96140156.pdf)
express relation cost using a separate system-solve time $T(E,m,L)$;
their factor-base polynomial can be a composition of low-degree maps,
but they do not give the required prime-field asymptotic solver.
[Amadori, Pintore and Sala (2017)](https://eprint.iacr.org/2017/609.pdf)
reduce a variant to a single polynomial-system solve. The preceding
[M61 report](../m61_interval_locator_20261129/REPORT.md) already tested
the full interval lift condition, direct table routes, and a compact
group-ring count circuit. The research KB tools are unavailable in this
runtime; these repository and primary sources are the fallback. This
study will not call an elementary $S_3$ substitution a new summation
polynomial or infer a fast six-sum algorithm from a fast pair query.

## Lead A: additive-difference pair locator

For a pair with distinct interval x values, let $x_2=x_1+d$,
$1\le d<X$. Substitution into $S_3(x_1,x_1+d,x(R))$ gives a polynomial
of degree at most four in $x_1$. A trial locator can factor or find
roots for each $d$, require both x values in the interval and rational
lifts, and check the recovered signed points add to $R$. Its measured
cost includes every $d$, root operation, lift, sign test and failed
query. Compare exact output to an explicit signed-pair table on a toy
curve and selected M61 coordinate targets. Distinct x and nonsquare
false roots are negative controls. A planted pair is the positive
control. The direct scan has $\Theta(B)$ quartic tests per pair target
even if each factorization is polylogarithmic in $p$; show whether the
full six-sum schedule uses it only $O(B)$ times or forces more calls.

## Lead B: five-sum coefficient extraction

Take $a_i=[P_i]+[-P_i]$ and
$e_5=[z^5]\prod_i(1+za_i)$ in the group ring. For first column $i$,
the required coefficient is $e_5^{(-i)}[R]$, where the superscript
deletes $a_i$. Any proposed batched extractor must return a signed
witness and preserve distinctness. Compare with direct dynamic
programming on a small curve. A shared $e_5[R]$ predicate is a known
false-positive control. Count materialized group-ring states, field or
group operations, and memory, including any preprocessing amortized
across $K$ relation targets. A compact formula alone is insufficient.

## Result standard

Freeze deterministic seeds, commands, source and raw outputs. Replay
positive, negative, false-lift, repeated-column and coordinate-input
controls. Separate exact arithmetic identities from measured costs and
unproved scaling assumptions. A concrete failure can close one lead;
it does not establish a lower bound on all locators. This protocol is
a replay specification written after exploratory scratch work began,
not a blinded prospective experiment.
