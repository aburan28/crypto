# Sources checked for the second lead batch

## Repository and knowledge base

- Reviewed the 189 directory names and lead inventory in
  `research/lead_sweep_20261110/`.
- Reviewed all 15 lead names and the program documentation in
  `research/prime_field_newleads_20261208/`.
- Read the existing hypergraph protocol and the digit-presentation protocol
  to identify the previous batch's correlation-screen limitation and the
  deferred CDCL(T)/F_p work.
- **KB unavailable**: `research-kb.kb_status` returned `disk I/O error` on
  2026-12-09.  No `source_id` receipt is therefore available.  Searches below
  are the fallback, not evidence that no other prior work exists.

The sources below inform mechanisms and assumptions; none is treated as
prior evidence that the proposed ECDLP mechanism works.

## Additive combinatorics and incidence geometry

- Ben Green, *Additive Combinatorics* lecture notes, especially the sumset,
  representation-count and additive-energy identities:
  https://people.maths.ox.ac.uk/greenbj/papers/additive-combinatorics.pdf
  These motivate measuring `r_k(R)` and additive energy, but do not predict
  useful structure in a random elliptic-curve factor base.
- Jean Bourgain, Nets Katz and Terence Tao, *A sum-product estimate in finite
  fields, and applications*:
  https://arxiv.org/abs/math/0301343
  The finite-field incidence bounds require hypotheses on the point/line
  sets; they are not automatic relation-yield bounds for elliptic curves.
- Audie Warren, *Incidences of Cubic Curves in Finite Fields*:
  https://www.combinatorics.org/ojs/index.php/eljc/article/download/v31i1p18/pdf
  Used to keep the incidence experiment focused on actual cubic-curve
  incidences and their degeneracies.

## Sparse elimination and zero-dimensional solving

- Bernd Sturmfels, *Solving Systems of Polynomial Equations*, section on
  sparse elimination and Canny–Emiris matrices:
  https://math.berkeley.edu/~bernd/cbms.pdf
  Sparse resultants depend on the actual Newton supports and can be
  degenerate for non-generic specialized systems.
- Laurent Busé and Carles Checa, *Toric Sylvester forms*:
  https://arxiv.org/abs/2209.11281
  Their compact elimination matrices have explicit toric/saturation
  assumptions; the protocol tests those assumptions rather than assuming a
  smaller matrix.
- Jean-Charles Faugère and Chenqi Mou, *Sparse FGLM algorithms*:
  https://arxiv.org/abs/1304.1238
  The zero-dimensional ideal, quotient dimension and multiplication-matrix
  sparsity are required inputs to the comparison.
- Achim Kehrein and Martin Kreuzer, *Computing border bases*:
  https://staff.fim.uni-passau.de/kreuzer/algebraic-oil/en/Publications/Kehrein_Kreuzer_computing_border_bases.pdf
  Used for the direct border-basis alternative and its finite-dimensional
  linear-algebra subproblems.

## SAT, knowledge compilation and proof complexity

- Adnan Darwiche and Pierre Marquis, *A Knowledge Compilation Map*:
  https://www.jair.org/index.php/jair/article/download/10311/24622
  d-DNNF supports tractable queries polynomial in the compiled artifact, not
  polynomial in the original formula; compilation cost must therefore be
  charged in full.
- Jinbo Huang and Adnan Darwiche, *DPLL with a Trace: From SAT to Knowledge
  Compilation*:
  https://www.ijcai.org/Proceedings/05/Papers/0876.pdf
  Used for the connection between exhaustive search traces and compiled
  query objects.
- Alfredo Braunstein, Marc Mézard and Riccardo Zecchina, *Survey propagation:
  an algorithm for satisfiability*:
  https://arxiv.org/abs/cs/0212002
  Survey propagation is heuristic and can reach paramagnetic or
  non-convergent states; every decimated result needs an exact solver/check.
- Marijn Heule, Oliver Kullmann, Siert Wieringa and Armin Biere,
  *Cube and Conquer: Guiding CDCL SAT Solvers by Lookaheads*:
  https://fmv.jku.at/papers/HeuleKullmannWieringaBiere-HVC11.pdf
  The protocol charges both lookahead partitioning and every conquered cube.
- Bart Selman, Henry Kautz and Bram Cohen, *Noise Strategies for Improving
  Local Search*:
  https://cdn.aaai.org/AAAI/1994/AAAI94-051.pdf
  Local search is incomplete; failed tries and exact fallback are mandatory.
- Alexander Razborov, *Lower bounds for the polynomial calculus*:
  https://link.springer.com/article/10.1007/s000370050013
- Jakob Nordström, *Proof Complexity and SAT Solving*, sections on
  Nullstellensatz and polynomial calculus:
  https://jakobnordstrom.se/docs/publications/ProofComplexityChapter.pdf
  These sources distinguish a small independently checkable refutation from
  the potentially much larger search needed to find one.

## Holonomic, spectral and tensor methods

- Doron Zeilberger, *The Method of Creative Telescoping*:
  https://sites.math.rutgers.edu/~zeilberg/mamarimY/ct1991.pdf
- Christoph Koutschan, *Creative Telescoping for Holonomic Functions*:
  https://www.ricam.oeaw.ac.at/files/reports/13/rep13-09.pdf
  A telescoper and certificate must be explicit; a fitted recurrence alone
  is not a proof or a relation-generation algorithm.
- Shlomo Hoory, Nathan Linial and Avi Wigderson, *Expander Graphs and their
  Applications*:
  https://www.math.ias.edu/~avi/PUBLICATIONS/MYPAPERS/HLW06/hlw06.pdf
  Spectral gap controls mixing under stated graph hypotheses; it does not by
  itself imply relation-matrix rank or lower ECDLP cost.
- Luke Oeding, *Tensor Decomposition and Algebraic Geometry*:
  https://simons.berkeley.edu/sites/default/files/docs/1743/slidesoeding.pdf
  Terracini's lemma and secant defect motivate the tangent-rank gate.  A
  defect is useful here only if it yields an explicit cheaper decomposition.

## Randomized algebraic verification

- Anupam Gupta, lecture notes on Freivalds verification and
  Schwartz–Zippel polynomial identity testing:
  https://www.cs.cmu.edu/~avrim/Randalgs11/lectures/lect0209.pdf
  The false-acceptance direction and degree/field-size bound are explicit.
  Final ECDLP answers still receive deterministic curve-arithmetic checks.

## Evidence gap

No external source was found in this scoped review that supplies a
sub-`sqrt(p)` prime-field ECDLP algorithm.  That sentence describes the
queries and sources above only; it is not a universal nonexistence claim.
