# Graph index calculus

## Scope
Review published graph and hypergraph models of index calculus, including relation graph connectivity and rank, using synthetic random graphs.

## Evidence requirements
- Cite original papers and distinguish theorems from heuristics.
- Use reproducible small synthetic examples; no production keys or deployed targets.
- Record negative results and limitations.
- Do not claim a breakthrough without independent verification.

## Run log
Initial charter; no experimental results yet.


### Run 1: Connectivity is not an incidence-rank certificate

**Status:** proved elementary finite example; exhaustive synthetic validation executed. Not a new cryptanalytic algorithm or novelty claim.

**Literature:** Cooper, Frieze and Pegden, *On the Rank of a Random Binary Matrix* (2019), https://doi.org/10.37236/8092, studies independent uniformly sampled fixed-weight binary columns. Cooper and Frieze, *Rank of the Vertex-Edge Incidence Matrix of r-Out Hypergraphs* (2022), https://doi.org/10.1137/21M1467572, studies a different random Boolean incidence model. Their publisher abstracts were checked; neither is invoked as a theorem about arbitrary coefficient matrices or finite nonbinary samples. Related repository work #4917, #4968 and #5122 was identified by bounded PR search; this note does not modify or claim to supersede those implementations.

**Proof:** Consider the four triples of a four-vertex set, with all four triples present. Its unsigned vertex-edge incidence matrix is A = J - I, where J is the 4-by-4 all-ones matrix. The hypergraph is connected. If Ax=0, writing s=sum(x_i) gives x_i=s for each i and hence 3s=0. Thus over F_3 its kernel is precisely the constant vectors, with rank 3; over F_2 and F_5 its kernel is zero, with rank 4. The incidence structure is identical in all three cases. Every proper subset of the four columns is independent in these fields, since any nonzero kernel vector of A has full support.

**Exhaustive finite experiment:** Draw four columns independently and uniformly, with replacement, from the four triples. Enumerate all 4^4 = 256 ordered samples; regard vertices not covered by the sample as isolated. Let d be the number of distinct triples. Connectedness is equivalent to d>=2, because any two distinct triples overlap and cover all four vertices. Independently compute modular matrix rank by ordinary row reduction for p=2,3,5. All 256 cases satisfy rank(A)=(d,min(d,3),d) across these fields.

| Connected | ranks over F2,F3,F5 | sample count |
|---|---|---:|
| no | 1,1,1 | 4 |
| yes | 2,2,2 | 84 |
| yes | 3,3,3 | 144 |
| yes | 4,3,4 | 24 |

The sample counts also follow by counting surjections onto d selected triples: choose(4,d) times d! times S(4,d), where S is a Stirling number of the second kind. Exactly 252 samples are connected; only 24 of those are full rank over F_2 or F_5, and none over F_3. This is an exact toy-model distribution, not a statistical estimate.

**Reproduction:** Enumerate the Cartesian product {0,1,2,3}^4. For each tuple t, construct the 4-by-4 matrix with entry 1 if row index i differs from t_j, otherwise 0. Compute rank by modular elimination separately for each listed field, then tally the rank triple and whether there are at least two distinct tuple entries. Local Python arithmetic executed all 256 cases with assertions; no Rust code added or compiled (documentation-only change).

**Negative result / scope:** Connectivity and field-independent support cannot certify numerical rank. The example has no elliptic curve, group elements, discrete logarithms, or real targets. It does not establish any speedup, rank law for a cryptographic relation stream, or asymptotic claim. No conjecture is proposed in this iteration.


### Run 2: Finite-field graph Laplacian rank is not incidence rank

**Status:** established elementary graph-theoretic identity and executed exhaustive synthetic checks; not a novel theorem or cryptanalytic algorithm.

**Literature:** Cooper, Frieze and Pegden (2019), https://doi.org/10.37236/8092, and Cooper and Frieze (2022), https://doi.org/10.1137/21M1467572, study different random incidence matrix models. Klee and Stamps, *Eigenvalues of Graph Laplacians Via Rank-One Perturbations* (2022), https://doi.org/10.1093/qmath/haab045, reviews Kirchhoff's matrix-tree theorem and gives spectral proofs. Chebotarev and Shamis, *Matrix-Forest Theorems*, https://arxiv.org/abs/math/0602575, also states the cofactor identity. Publisher text/abstracts checked; no claim of a full independent literature proof audit.

**Proof:** For a simple graph with n vertices and c connected components let B be an oriented vertex-edge incidence matrix and L=B B^T. Over any field, ker(B^T) consists of vectors constant on each component, so rank(B)=n-c. Over F_p, rank(L)<=rank(B), and equality need not hold. For a connected graph, L has zero row and column sums. Its rank is n-1 exactly when its reduced principal minor is nonsingular: if rank=n-1, its adjugate is nonzero and both its columns and rows lie in the one-dimensional constant-vector kernel, so every cofactor is the same nonzero scalar. Conversely, a nonzero cofactor implies rank>=n-1. By Kirchhoff's theorem this cofactor is the integer number of spanning trees tau reduced modulo p. Therefore rank(L)<n-1 iff p divides tau. For example, the triangle has tau=3; over F_3 its Laplacian is the negative all-ones matrix of rank 1, while B has rank 2.

**Exhaustive validation (executed locally, Python exact arithmetic):** Enumerate every labeled simple graph on five vertices, equivalently the entire uniform G(5,1/2) probability space (1024 graphs, 728 connected). For each of p=2,3,5,7, use modular row reduction to compute both ranks; count components independently and, for connected graphs, enumerate all four-edge subsets and count connected subsets as spanning trees. All 4096 graph-field checks passed: rank(B)=5-c, rank(L)<=rank(B), and for connected graphs the deficiency iff p divides tau.

| Field | rank(L)=1 | rank(L)=2 | rank(L)=3 | rank(L)=4 | deficient |
| --- | ---: | ---: | ---: | ---: | ---: |
| F2 | 0 | 40 | 240 | 448 | 280 |
| F3 | 0 | 30 | 260 | 438 | 290 |
| F5 | 1 | 10 | 67 | 650 | 78 |
| F7 | 0 | 0 | 60 | 668 | 60 |

Each row totals 728; every connected graph has incidence rank 4 in each field. Counts are conditional on connectivity; this is exhaustive enumeration, not a sampling estimate.

**Reproduction:** Order the ten unordered vertex pairs lexicographically. Iterate masks 0..1023, selecting pairs whose bits are set. Construct B with +1 at the smaller endpoint and -1 at the larger; compute L by ordinary integer matrix multiplication. Count components by merging endpoint sets. Enumerate all four-edge subsets of connected graphs and count those with a single component. For each prime above, use exact modular Gaussian elimination on B and L and assert the three identities in the preceding paragraph. Tally rank(L) only on connected graphs. No new repository executable, Rust unavailable in this run; no CI run.

**Negative result / scope:** A graph Laplacian or Gram matrix is not a field-independent rank proxy for its incidence matrix. This is a standalone graph theory sanity check, not a statement about the distribution of algebraically generated relation matrices, nor a proposal for a faster index calculus algorithm. No elliptic curve, discrete logarithm, deployed target or key was involved. Prior charter and bounded related code/PR search checked; repository-wide uniqueness is not certified.


### Run 3: Spanning-tree count does not determine finite-field nullity

**Status:** proved identity and discriminating finite counterexample; exhaustive standalone validation executed. No novelty or performance claim.

**Sources:** Bruhn, Kosuch and Win Myint, *Bicycles and left–right tours in locally finite graphs* (2009), https://doi.org/10.1016/j.ejc.2008.06.002, defines the binary bicycle space as the intersection of cut and cycle spaces. Lamey, Silver and Williams, *Vertex-Colored Graphs, Bicycle Spaces and Mahler Measure*, https://arxiv.org/abs/1408.6570, considers colorings and bicycle spaces over a field. Gaudry, Thomé, Thériault and Diem (2007), https://doi.org/10.1090/S0025-5718-06-01900-4, distinguishes a heuristic graph-based variant and a restricted rigorously analyzed variant for higher genus. Abstracts and available indexed article text checked, not full independent proof audits; direct Elsevier DOI fetch failed. Sources checked (KB): dedicated research-KB unavailable in this runtime; fallback charter, merged PRs #6205, #6212, #6248 and bounded repository search for "bicycle space" and related PRs.

**Proof:** With oriented incidence B and L=B B^T, define the cycle space Z=ker B and cut space U=im B^T over a field. The map B^T restricted to ker L has image Z intersect U and kernel ker B^T. Rank-nullity yields dim(Z intersect U)=rank(B)-rank(L)=n-c-rank(L). Over F2 the intersection is the binary bicycle space. Run 2's spanning-tree divisibility criterion detects whether this dimension is positive on a connected graph, but cannot determine its magnitude from the tree count alone.

**Discriminating counterexample:** On vertices 0..5, take the following two connected simple graphs, with edges in the displayed order.

- A: (0,2),(0,3),(0,4),(0,5),(1,2),(1,3),(1,4).
- B: (0,2),(0,3),(0,4),(0,5),(1,4),(1,5),(2,3).

Both have six vertices, seven edges, cycle-space dimension two and exactly twelve spanning trees. Direct enumeration gives binary bicycle dimensions two and one respectively, hence Laplacian ranks three and four. The binary bicycle edge masks (bit i corresponds to edge i, zero based) are {0,51,85,102} and {0,60}. Thus even the joint data (n,m,c,tau) do not determine binary Laplacian rank.

**Executed finite experiment:** All 2^15 labeled simple graphs on six vertices were enumerated locally with Python. For each graph, construct the integer Laplacian, compute its reduced principal determinant by exact fraction-free elimination, and retain graphs with nonzero determinant (connected). Compute rank over F2 independently by XOR elimination. The resulting exact conditional counts among 26704 connected graphs:

| Bicycle dimension | Count |
| ---: | ---: |
| 0 | 13888 |
| 1 | 10620 |
| 2 | 2090 |
| 3 | 105 |
| 4 | 1 |

The first witnessed pair in the lexicographic edge-bit mask enumeration with equal (m,tau) but distinct deficiency is the pair above. Independent witness check: enumerate all choose(7,5)=21 edge subsets per graph and count connected subsets (12 each); enumerate all 64 vertex subsets and collect distinct cut masks (32 each); enumerate all 128 edge subsets and collect even-degree masks (4 each); intersect these mask sets to obtain the reported bicycles. Both independent witness checks executed and passed. No Rust compiler available; no new repository executable or repository CI run.

**Negative result / scope:** This falsifies the inference that a spanning-tree count plus basic graph size determines finite-field rank deficiency. The exact census is for a standalone uniform simple-graph model conditioned on connectivity, not a model of elliptic relations. No deployed curves, keys, group operations or cryptanalytic workload; no PCC claim or performance claim. The repository's full CI, Conductor and knowledge-base checks were unavailable in this runtime; no merge authorization or verification is inferred.


### Run 4: Signless Gram rank and odd-unicyclic subgraphs

**Status:** known graph-theoretic identities, elementary negative witness, and exhaustive standalone synthetic validation. No novelty, cryptanalytic or performance claim.

**Sources:** Monfared and Mallik, *An Analog of Matrix Tree Theorem for Signless Laplacians*, Linear Algebra and its Applications 560 (2019), 43–55, https://arxiv.org/abs/1805.04759 (original author text, Observation 1.6 and Lemmas 2.2–2.3 inspected); https://mds.marshall.edu/mathematics_faculty/73/ confirms publication metadata. Cooper, Frieze and Pegden, https://doi.org/10.37236/8092, concerns an independent uniform fixed-weight binary matrix model, not arbitrary Gram matrices. Diem, https://arxiv.org/abs/math/0606607, concerns a restricted higher-genus model and does not transfer to these graph-only measurements. Original abstracts checked. Related PR #4504 already addresses weighted incidence rank; this note instead audits signless Gram rank and does not repeat or extend that relation algorithm. Bounded PR searches for signed graph, signless and balanced components, plus code search for signless Laplacian, performed; repository-wide uniqueness not certified.

**Proof:** For a simple graph with n vertices, let N be the unsigned vertex-edge incidence matrix (two +1 entries per column), Q=N N^T, c the number of connected components, and b the number of bipartite components including isolates. The equations N^T x=0 require x_u=-x_v on every edge. Each connected bipartite component permits exactly one free scalar; an odd cycle forces that scalar to vanish in odd characteristic. In characteristic two every connected component permits exactly one free scalar. Hence rank(N)=n-b in odd characteristic and n-c in characteristic two. Always rank(Q)<=rank(N), but equality need not hold. In particular for K4, Q=2I+J, where J is the all-ones matrix; over F3, Q has rank 3 and N has rank 4. Thus even a connected nonbipartite graph with full unsigned incidence rank can have a singular Gram matrix.

**Known determinant identity (independent derivation):** Cauchy–Binet expresses det(Q) as the sum of squared determinants of all n-column submatrices of N. A nonzero square minor must have equal numbers of edges and vertices in each connected component of the selected spanning subgraph (otherwise the rectangular component blocks prevent full rank). Every such component is unicyclic. Removing leaves by cofactor expansion reduces its determinant to that of its cycle, which is zero for even length and has absolute value 2 for odd length. Therefore det(Q)=sum_H 4^{k(H)}, over spanning subgraphs H all of whose connected components are odd-unicyclic, with k(H) their component count. This is a known signless matrix-tree analogue, not a new theorem. For connected nonbipartite graphs over odd F_p, full incidence rank is n, but Gram rank drops exactly when p divides this weighted count. For K4 the integer determinant is 48.

**Executed synthetic validation:** All 1024 labeled simple graphs on five vertices (uniform G(5,1/2)) enumerated locally in exact Python arithmetic. There were 728 connected graphs, of which 533 were nonbipartite. For every graph, independently compute det(Q) by the signed permutation expansion and compare to the weighted sum over its spanning odd-unicyclic subgraphs. All 1024 determinant comparisons passed. For every graph and p in {2,3,5,7}, direct modular row elimination on N and Q and independent component two-coloring agreed with the rank formula and inequality (4096 graph-field checks). On the 533 connected nonbipartite graphs, the rank loss rank(N)-rank(Q) was distributed as follows:

| Field | Loss 0 | Loss 1 | Loss 2 | Loss 3 | Loss 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| F2 | 323 | 180 | 30 | 0 | 0 |
| F3 | 342 | 135 | 45 | 10 | 1 |
| F5 | 473 | 60 | 0 | 0 | 0 |
| F7 | 533 | 0 | 0 | 0 | 0 |

All odd-field cases in this subset passed the additional determinant divisibility equivalence (1599 checks). These are exact finite counts, not extrapolations. In F2 the incidence rank is 4, whereas in each odd field it is 5 for the subset. A reproducible F5 witness on vertices 0..4 has edges (0,1),(0,2),(0,3),(0,4),(1,2),(1,4),(2,3); det(Q)=60, rank(N)=5, rank(Q)=4.

**Reproduction:** Order the ten unordered pairs lexicographically and iterate masks 0..1023. First collect five-edge masks for which each connected component has equal vertex/edge counts and fails bipartite two-coloring (162 masks); assign each weight 4 raised to its component count. For each graph form N and Q by the definitions, sum weights of the collected masks contained in the graph, and compare to det(Q) by the 5! signed permutation expansion. Compute modular ranks by pivoting on nonzero entries, scaling by the inverse modulo p and eliminating below each pivot. Tally losses only for connected nonbipartite graphs. This was a documentation-only change; local Python was used because rustc was not available. No repository CI executed.

**Limitations / negative result:** Replacing a rectangular matrix by its unsigned Gram matrix can distort rank in finite fields. This only establishes a graph representation caveat. No general law for elliptic curve relations, asymptotic extrapolation, new algorithm, conjecture or performance claim; no curves, group elements, real keys or deployed targets were used. The absence of rank loss over F7 in this finite census is an observation, not a theorem about larger graphs. Multi-component odd-unicyclic contributions with more than one cycle component require at least six vertices and were not covered in this census; the determinant identity covers them mathematically. No CI or merge authorization inferred.
