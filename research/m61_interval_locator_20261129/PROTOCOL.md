# M61 interval six-sum locator: bounded protocol

## Question and cost boundary

On the public synthetic curve $E:y^2=x^3-3x+40$ over
$p=2^{61}-1$, test whether the interval base supplies any *computable*
coordinate-input six-point relation route with total work near
$B^2$, where $B\asymp p^{1/6}$. The selected group has order
$7r$, $r=329406144237565159$ prime. A row is valid only after
the signed point equality is checked on $E$, cofactor projection is
checked, and the matrix rank is measured modulo $r$. No projected target
scalar may enter a witness locator.

The primary base is one canonical rational lift per $0\le x<3500$:
the prior exact census found $B=1764$ liftable x values. Check that
projection by $[7]$ leaves $B$ distinct nonzero columns before using
this count in a relation ledger. For a subgroup target $T=aG+bQ$, a
raw six-point decomposition may equal any $T+\tau$ with
$\tau\in E[7](\mathbb F_p)$; all seven shifts and every attempted
target call must be charged. A signed distinct-column six-tuple has
modeled mean $64\binom{B}{6}/\#E$ matches per raw target, before
torsion shifts and rank effects. This is a supply model, not a locator.

The proposed $1+5$ organization forms at most $2KB$ signed
residuals $R_{j,i,\epsilon}=T_j-\epsilon P_i$ for $K$ raw targets,
or seven times that if every torsion shift is used. It contains every
six-point witness. Meeting $\widetilde O(B^2)$ across $K=\Theta(B)$
targets requires a five-point membership **and witness** oracle costing
$\widetilde O(1)$ amortized per residual after at most
$\widetilde O(B^2)$ target-independent or batch setup. Count field
operations, point additions, memory, failed calls, row rank, sparse
solve, both descents, and final verification. Compare the complete
same-target bill with rho; a tuple-count or membership bit cannot pass.

## Frozen controls

1. **Exact six-sum baseline.** On toy $p=131071$, use canonical
   interval lifts and cofactor-37 projection to the order-3541 subgroup.
   For $B=7,8,9,10,11$, enumerate all signed distinct-column six-tuples
   into a coordinate-keyed table. For five fixed target scalars per base,
   pass only $G,Q$ coordinates into relation recovery. Verify each row
   by group addition, augmented rank $B+1$, recovered log, table setup,
   failed queries, and matched same-target rho point additions. This
   arm validates the pipeline while charging its $\Theta(B^6)$ table.
2. **Rational-lift screen for an x-only circuit.** Use all integer
   $x<X$, including nonsquare $x^3-3x+40$, because their vanishing
   polynomial is the structured falling factorial
   $F_X(Z)=\prod_{i=0}^{X-1}(Z-i)$. For a nonzero rational five-sum
   residual with distinct x leaves, derive and test that a spurious
   $S_6$ root must contain a zero-sum subset of exactly three or four
   nonsquare lifts. Map those lifts to the rational quadratic twist
   $E':Y^2=X^3-3X-40$ via $X=-x$, and enumerate signed distinct-x
   three- and four-point zero sums with a pair table. Check toy bounds
   $X=18,24,40$ and selected $X=3500$. Record actual work and
   memory. Absence of such twist subsets would validate only the
   rationality filter for this finite base, not an efficient $S_6$
   evaluator or witness extractor.
3. **Locator candidate and obstruction.** Test any explicit batch
   resultant, transposed evaluation, or circuit-aware remainder method
   on a frozen toy base and coordinate target set. Count every shifted
   residual state and field operation; compare direct enumeration and
   the known fixed-remainder failure. A positive result must return the
   five signed rational leaves and verify the exact point sum, rather
   than just reporting a polynomial zero. A negative result names the
   restricted representation it excludes.

Outputs are deterministic and retained beside their sources. An
independent replay compares non-timing fields exactly. No positive
`PCC-*` result, M61 solver, or exponent claim follows from the
baseline or the rationality screen alone.

## Sources checked and prior result

- [Semaev, *Summation Polynomials and the Discrete Logarithm Problem on
  Elliptic Curves* (2004)](https://eprint.iacr.org/2004/031.pdf),
  especially the bounded-coordinate proposal and the quadratic-extension
  lift caveat.
- [Petit, Kosters and Messeng, *Algebraic Approaches for the Elliptic
  Curve Discrete Logarithm Problem over Prime Fields* (2016)](https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf),
  especially the factor-base polynomial and the unresolved decomposition
  cost in its partial analysis.
- [Amadori, Pintore and Sala, *On the Discrete Logarithm Problem for
  Prime-Field Elliptic Curves* (2017)](https://eprint.iacr.org/2017/609.pdf),
  especially the single-system variant and its remaining Gröbner step.
- Repository [M61 locator contract](../m61_root_relation_20261126/locator_contract.md)
  and the prior scratch interval-grid and batch-resultant audits in
  `/workspace/m61_parallel_screens_20261129/`. The latter already
  falsifies reuse of one fixed quotient after elliptic translation;
  this protocol does not claim that obstruction for all circuits.

The research-KB MCP tools and local wrapper catalog were unavailable in
this executor. The three primary papers and the repository's M61 fixture
were consulted directly; novelty beyond those sources is not asserted.
