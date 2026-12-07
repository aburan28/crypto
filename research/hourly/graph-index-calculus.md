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


### Run 5: Pairwise multiplicities do not determine hypergraph incidence rank

**Status:** proved finite counterexample; exhaustive conditional synthetic census executed. This is an elementary representation limitation, not a novelty, performance or cryptanalytic claim.

**Literature:** Bresler, Guo, Polyanskiy and Yao, *Partial and Exact Recovery of a Random Hypergraph from its Graph Projection* (COLT 2025), https://proceedings.mlr.press/v291/bresler25a.html, studies recovery under independent random hyperedge inclusion, with and without pair multiplicities. Morgan and Guo, *Achievability of Heterogeneous Hypergraph Recovery from its Graph Projection* (March 1, 2026 preprint), https://arxiv.org/abs/2603.01268, addresses heterogeneous random hypergraphs; its stated optimality conjecture is not used here. Cooper, Frieze and Pegden (2019), https://doi.org/10.37236/8092, studies independent uniform fixed-weight binary columns. Diem, https://arxiv.org/abs/math/0606607, analyzes a restricted higher-genus index-calculus model. Original author/publisher abstracts checked, not full proof audits. The present deterministic witness is not a counterexample to probabilistic recovery theorems. Prior charter runs 1–4 and PRs #6205 and #6299 checked; both PRs merged. Bounded repository PR searches for Pasch rank, hypergraph projection rank, and pairwise co-occurrence returned no matching specific witness (related #5122 and #4288 identified by title); repository-wide uniqueness not established.

**Proof / negative result:** Let A and B be simple 3-uniform hypergraphs on vertices 0..5. Write triples as concatenated vertex labels. Take A0={012,034,135,245}, B0={013,024,125,345}, and add the same three edges C={014,015,025} to both. The initial four-edge sets form a Pasch trade: expanding the triples into unordered pairs gives the same pair multiset on each side. The degrees are also equal because twice a vertex's degree is its total pair multiplicity. Thus the seven-edge graphs A=A0 union C and B=B0 union C have identical integer matrices N N^T, where N is their respective vertex-edge incidence matrix. Both are connected (already A0 and B0 cover the six vertices in one component), and their vertex and edge counts are identical.

Over F2, a vector x in the left kernel of either incidence matrix satisfies x0+x1+x4=x0+x1+x5=x0+x2+x5=0 from C. Consequently x4=x5=x0+x1 and x2=x1. For A, edge 012 forces x0=0, edge 034 gives x3=x1, and edge 135 forces x3=0. All coordinates vanish. For B, edge 125 forces x5=0, hence x0=x1=x2; edge 013 then gives x3=0. The remaining edges impose no additional conditions, so the kernel consists exactly of zero and (1,1,1,0,0,0). Thus rank_F2(N_A)=6 and rank_F2(N_B)=5. Identical weighted pair projections, even including exact diagonal degree counts, do not determine incidence rank. This is stronger than showing that a Gram matrix can lose rank for one graph: no function of the full integer Gram matrix can recover rank for every 3-uniform hypergraph over F2.

**Executed synthetic census:** There are 12 triples on six vertices outside A0 union B0. For each k=0,1,2,3, exhaustively choose a common k-element subset C of these 12 triples; equivalently this is the exact uniform distribution on common extensions of the fixed trade at each k, not the independent random hypergraph model. Compute the full integer Gram matrix independently from membership indicators, and compute incidence rank over F2,F3,F5,F7 by modular elimination. Independently enumerate all 64 binary left-kernel masks for each side and verify their count equals 2^(6-rank). All 299 pairwise Gram equalities and 598 binary kernel-count checks passed. Rank-pair distributions over F2:

| k | pairs tested | (3,3) | (4,4) | (5,5) | (6,5) | (5,6) | (6,6) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 |
| 1 | 12 | 0 | 12 | 0 | 0 | 0 | 0 |
| 2 | 66 | 0 | 6 | 60 | 0 | 0 | 0 |
| 3 | 220 | 0 | 0 | 60 | 32 | 32 | 96 |

At k=3, 64/220 pairs have unequal binary rank (29.09%). No unequal-rank pair was found over F3,F5,F7 in the 299-pair census; this is a finite observation only. The displayed witness has ranks (6,5), (5,5), (6,6), (6,6) in F2,F3,F5,F7 respectively. Its shared integer Gram matrix, with rows in vertex order, is ((5,3,2,1,2,2),(3,4,1,1,1,2),(2,1,3,0,1,2),(1,1,0,2,1,1),(2,1,1,1,3,1),(2,2,2,1,1,4)).

**Reproduction (executed Python 3, standard library only):** Construct A0 and B0 from the triples above, enumerate all three-subsets of range(6), discard those in either set, then iterate itertools.combinations of the remaining 12 for k=0..3. For each side use rows indexed by triples and columns indexed by vertices (transpose of N); pivot on a nonzero residue, scale by the modular inverse and eliminate below it. For the independent binary check, enumerate masks s=0..63, retaining a mask iff sum((s>>v)&1 for v in e) is even for every edge e. Form Gram entries by summing membership of both i and j across edges. Assert equality for both sides and the binary kernel cardinality relation for each. Tally rank pairs at each k. No new executable committed; Rust compiler unavailable locally.

**Limitations:** The fixed trade extension family is deliberately conditioned and small, and cannot estimate rank failure probabilities for actual relations or even general random hypergraphs. Odd-characteristic rank non-identifiability under this precise projection, larger arities and other trade sizes remain untested beyond the stated checks. No new conjecture, acceleration, group operations, deployed curves, real keys, repository CI or independent PCC verification; do not automatically merge.


### Run 6: Complement trades preserve odd-characteristic column spaces

**Status:** elementary proof, negative result for the scope of the previous binary witness, and extended exhaustive synthetic validation. No novelty or cryptanalytic performance claim.

**Sources and prior work:** Read charter runs 1–5 and confirmed #6205, #6299 and #6322 merged. Bounded PR searches for Pasch complement, Pasch odd characteristic, and hypergraph rank found the previous witness and related work, but no specific complement-space proof. Cooper, Frieze and Pegden (2019), https://doi.org/10.37236/8092, studies iid uniform fixed-weight binary columns; Bresler, Guo, Polyanskiy and Yao (COLT 2025), https://proceedings.mlr.press/v291/bresler25a.html, studies probabilistic hypergraph reconstruction from projections, including multiplicities. Both original publisher abstracts checked. Diem's original abstract, https://arxiv.org/abs/math/0606607, and indexed author text of Gaudry, Thomé, Thériault and Diem (2007), https://doi.org/10.1090/S0025-5718-06-01900-4, concern restricted higher-genus double-large-prime models, not arbitrary unsigned hypergraphs. No full proof audit of these publications.

**Proof (general complement lemma):** Let H be a k-uniform r-regular hypergraph on a set of 2k vertices, k>0, with m edges. Counting incidences gives m=2r. Write N for its vertex-edge incidence matrix, u for the all-ones vertex vector, and N' for the incidence matrix of the edgewise complements (in the same order). Each column b_j of N' is u-a_j where a_j is the corresponding column of N. Hence, over every field, span(N,u)=span(N',u). If common additional columns C are appended, the two resulting spans still agree after adjoining u. Their dimensions therefore differ by at most one. Also N 1=r u=N' 1, since complement degrees are m-r=r. If r is nonzero in the field then u belongs to both spans before adjoining C, so span(N,C)=span(N',C), including equality of left kernels, for every common extension C. Over the integers N'N'^T=NN^T+(m-2r)uu^T=NN^T. These statements also apply to a block embedded in a larger vertex set, with u the indicator vector of the block and zeros outside it.

**Application / negative result:** In run 5, A0={012,034,135,245}, B0={013,024,125,345}; the latter consists precisely of the complements of A0 on six vertices. Each vertex occurs twice. The lemma proves identical column spaces over every field of characteristic other than two, regardless of the choice or number of common edges, including on additional vertices. Thus the absence of odd-characteristic rank differences in run 5 was not merely a finite observation: this particular construction cannot witness them. More generally a sequence of such Pasch trades preserves the column space in odd characteristic, provided all columns outside each traded block are unchanged. No corresponding equality is asserted in characteristic two, where run 5 supplies a counterexample; the rank difference from a single trade is nevertheless at most one. This does not prove rank invariance for arbitrary pairs with equal Gram matrices.

**Executed synthetic validation:** Extended the previous census from k=0..3 common edges to all 2^12=4096 subsets of the 12 available triples. For each subset, exact Python 3.13.5 modular Gaussian elimination computed rank(A0+C), rank(B0+C), and rank(A0+B0+C) over F3,F5,F7,F11. Equality of all three ranks (a check of identical spans, not merely ranks) passed in all 16384 pair-field checks. Independent binary left-kernel enumeration of all 64 masks verified 8192 rank/kernel cardinality checks. All 4096 integer Gram comparisons and binary rank-gap-at-most-one checks passed.

| Common edges k | Extension pairs | Unequal binary ranks |
|---:|---:|---:|
| 0 | 1 | 0 |
| 1 | 12 | 0 |
| 2 | 66 | 0 |
| 3 | 220 | 64 |
| 4 | 495 | 96 |
| 5 | 792 | 48 |
| 6 | 924 | 8 |
| 7 | 792 | 0 |
| 8 | 495 | 0 |
| 9 | 220 | 0 |
| 10 | 66 | 0 |
| 11 | 12 | 0 |
| 12 | 1 | 0 |

216 of 4096 pairs differ in binary rank, exactly 108 in each direction (6,5) and (5,6). The absence of unequal ranks for k>=7 in this fixed family is an exhaustive finite observation, not a general threshold theorem.

**Reproduction:** Use the run 5 reproduction procedure, extend combinations to k=0..12 and fields to {2,3,5,7,11}. For odd primes also concatenate A0, B0 and C before computing rank, and assert equality with both separate ranks. For F2 enumerate the binary kernels as before and assert the absolute rank difference is at most one. No new executable committed; rustc not on PATH, local standard-library Python used. No repository CI or independent verifier ran.

**Limitations / untested:** General non-complement trades and arbitrary equal-Gram odd-characteristic hypergraphs are outside this proof. The census is a conditioned synthetic family, not an estimate of the law for independent hyperedges or algebraically generated relation matrices. No curve, key, discrete logarithm, speedup, new algorithm or new conjecture is claimed. Do not automatically merge.


### Run 7: Equal integer Gram matrices can conceal ternary incidence rank

**Status:** proved explicit odd-characteristic counterexample; exact synthetic census executed. No novelty or performance claim. This resolves the general odd-characteristic question left open by Run 6 in the negative (not for every odd prime).

**Sources and prior work:** Read charter runs 1–6 and confirmed PR #6346 merged. Bounded PR searches for "affine plane" and "rank", "Gram" and "trade", and "hypergraph" and "Gram" found previous #6322/#6346 but no matching affine-plane witness. Bresler, Guo, Polyanskiy and Yao, *Partial and Exact Recovery of a Random Hypergraph from its Graph Projection* (COLT 2025), https://proceedings.mlr.press/v291/bresler25a.html, studies iid hyperedge sampling and reconstruction with and without multiplicities. Cooper, Frieze and Pegden, *On the Rank of a Random Binary Matrix*, https://doi.org/10.37236/8092, studies uniform independent fixed-weight columns over F2. Diem, https://arxiv.org/abs/math/0606607, requires a cyclic degree-zero class group and bounded-degree plane model for its fixed-genus expected complexity theorem. Original abstracts checked; none imply a rank law for this conditioned finite model. Finite-geometry incidence ranks are classical (Hamada, 1968, https://doi.org/10.32917/HMJ/1206138660, bibliographic reference identified, full text not audited). No novelty claim for those ranks or this construction.

**Proof / negative result:** Label the nine points of F3^2 by 3x+y for x,y in {0,1,2}. Let A consist of all twelve affine lines, namely the three x=constant lines and the nine y=mx+b lines for m,b in F3. Let B be the image under the transposition of labels 0 and 1. Each point belongs to four lines, each pair belongs to exactly one, so the integer incidence Gram matrix of either is 3I+J (diagonal 4, off-diagonal 1). Both are connected simple 3-uniform hypergraphs. Append C={013,024} to both, where digits denote vertex labels. Neither triple is a line in either design. Therefore the new Gram matrices are still identical over the integers, and both hypergraphs have 14 distinct edges.

Over F3 the left kernel of A consists exactly of evaluation vectors of affine functions a+bx+cy. Each such function has sum zero on every affine line, giving dimension at least three. The six horizontal and vertical line constraints have rank five: their only linear dependency comes from the sum of the three constraints in each parallel class being the same. The function xy satisfies these six constraints but has nonzero sum 2 on the diagonal y=x. Thus an additional independent constraint gives rank at least six and proves the kernel has dimension exactly three. For B the same kernel description holds after swapping coordinates 0 and 1. On affine functions the two added triples impose, respectively, b+c=0 and b=0 for A, since the sum of the constant term is zero and their coordinate sums are (1,1) and (1,0). For B, the inverse permutation fixes triple 013 as a set and takes 024 to 124, whose coordinate sum is (1,1). Both constraints on B's kernel therefore reduce to b+c=0. Thus the extended A has kernel dimension one and rank eight, whereas extended B has kernel dimension two and rank seven. This is a deterministic counterexample to recovering incidence rank over F3 from the integer Gram matrix, even when the two hypergraphs are simple, connected, uniform and of identical size.

For comparison, det(3I+J)=12*3^8. For every prime other than 2 and 3 the original Gram matrix is invertible, so both base incidence matrices have full row rank nine, as do arbitrary extensions. This is a proven limitation of this witness; not an assertion about other constructions. No general odd-prime rank invariance is claimed.

**Executed census:** The two designs have six common lines, hence 18 distinct lines in their union. The 66 remaining triples were used for every common extension of sizes 0, 1 and 2 (2212 pairs in total). Exact Python 3.13.5 elimination and independently constructed integer Gram matrices gave the following distribution over F3:

| Common edges | Pairs | (6,6) | (7,7) | (7,8) | (8,7) | (8,8) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 | 0 | 0 | 0 |
| 1 | 66 | 0 | 66 | 0 | 0 | 0 |
| 2 | 2145 | 0 | 237 | 288 | 288 | 1332 |

All 2212 integer Gram equalities and 6636 pair-field full-rank assertions over F5,F7,F11 passed. Independently enumerating all 3^9 vectors for A, B, A+C, B+C yielded respective kernel sizes 27,27,3,9, consistent with the proof and elimination. Thus 576 of 2145 two-edge extensions have unequal ternary rank; the fraction is conditional on this finite family and is not a general random hypergraph probability.

**Reproduction:** Generate A as described, sorting labels within triples; construct B by swapping 0 and 1 and sorting. Enumerate itertools.combinations(range(9),3), excluding all triples in A or B. For each k=0,1,2 and each k-subset C of those 66 triples, form rows indexed by triples with nine membership indicators, compute modular rank by forward elimination with nonzero pivots scaled by pow(pivot,-1,p), and tally rank pairs. Form integer Gram entries by summing joint membership over each edge set, assert equality, and assert both ranks equal nine for p in {5,7,11}. For the independent witness check, enumerate itertools.product(range(3),repeat=9) and count vectors whose coordinates sum to zero on every triple, separately for the four sets in the preceding paragraph. This exact standalone Python check was executed locally; rustc unavailable, documentation-only update, no CI run.

**Limitations / untested:** The witness addresses an unsigned incidence model in characteristic three, not general signed or weighted matrices or rank distributions for actual elliptic relations. Other odd characteristics, larger designs, independent external replication and repository CI remain untested beyond the stated theorem and census. No conjecture, deployed curve, real key, discrete logarithm, new attack or asymptotic acceleration is claimed. Do not automatically merge.


### Run 8: Equal-Gram simple uniform hypergraphs can have different rank in every odd prime characteristic (2026-12-01)

**Status:** proved elementary general construction; executed small synthetic validation. No novelty or cryptanalytic performance claim.

**Prior work and sources:** Read the current charter, runs 1–7, and confirmed initial PR #6205 and latest #6357 closed/merged. Bounded PR searches for "affine plane" "Gram", "rank" "all primes", and "graph" "Gram" "gadget" found #6357 but no specific construction below. The original abstracts of Cooper, Frieze and Pegden (2019), https://doi.org/10.37236/8092, and Bresler, Guo, Polyanskiy and Yao (COLT 2025), https://proceedings.mlr.press/v291/bresler25a.html, distinguish independent fixed-weight binary incidence matrices and iid random hypergraph reconstruction from projections, respectively. Diem (2006), https://arxiv.org/abs/math/0606607, proves a restricted fixed-genus complexity result with bounded-degree plane models and cyclic degree-zero class groups; it does not imply a rank distribution for these synthetic examples. Classical finite geometry incidence ranks: Hamada (1968), https://doi.org/10.32917/HMJ/1206138660 (bibliographic reference, not full-text audited); the following proof does not require his rank formula. No claim of literature-wide novelty.

**Theorem / negative result:** For every odd prime p there exist connected simple p-uniform hypergraphs on p^2+p vertices, with p(p+1)+3 edges each, identical integer incidence Gram matrices, and incidence ranks differing by exactly one over F_p. Unlike the previous ternary example, this works for every odd characteristic, although the uniformity grows with p.

**Proof:** On V=F_p^2 let A be the set of all affine lines. Every point lies on p+1 lines and every distinct pair lies on exactly one, giving integer Gram pI+J. Choose a line L, a point a in L and a point b outside L. Let sigma transpose a and b and let B=sigma(A). Then B has the same Gram and rank as A; denote their rank over F_p by r. Let f be a nonzero linear functional on V constant on L, so f(a) != f(b). For odd p the sum of f over every affine line vanishes: the constant contribution is p times a constant and the varying contribution is a multiple of sum_{i=0}^{p-1} i = p(p-1)/2. Consequently the vector g(z)=f(sigma(z)) annihilates every B column, but its sum on L is f(b)-f(a) != 0. Hence the incidence vector of L belongs to the column span of A but not that of B.

Introduce p new vertices, consisting of one vertex w and a set U of p-1 other vertices, and choose v in L. Append the following same three edges to both designs: C1=(L minus {v}) union {w}, C2=U union {w}, C3=U union {v}. They are distinct p-sets, contain new vertices and cannot duplicate old edges. Both augmented hypergraphs are connected: the original plane is connected and the three edges connect every new vertex to it. Gram equality persists since both sides add exactly the same column outer products. On the new coordinates the three columns project to e_w, e_w+1_U, and 1_U, spanning a two-dimensional space with unique dependence up to scale C1-C2+C3. In the original coordinates that combination is precisely the indicator of L. Thus adjoining the three columns increases rank by 2 plus the indicator that L is not already in the old span. This proves rank(A+C)=r+2 and rank(B+C)=r+3.

This construction needs neither parallel edges nor any assumed affine-plane p-rank formula. It resolves the previous question for variable arity. It does not establish a fixed-arity counterexample for every odd prime; in particular no conclusion about 3-uniform hypergraphs in characteristics greater than three follows.

**Executed synthetic validation:** Local Python 3.13.5, standard library only. For each p in {3,5,7,11}, construct the fixed affine plane, then test one canonical configuration and ten seeded random choices of line, swapped points and v (44 pairs total; sampling with replacement of configurations). Compute exact modular ranks by ordinary elimination, integer Gram entries by counting unordered pairs with repetition, connectedness by independent reachable-vertex expansion, and simplicity and arity by explicit set checks. In every case also check the rank of the auxiliary projection is two, that L raises the B rank by one, and independently find an affine linear functional constant on L and evaluate its permuted values on every B line and on L. All assertions passed. These are conditioned synthetic instances, not independent random hypergraphs or estimated probabilities.

| p | Vertices | Edges per side | Base rank | Extended A rank | Extended B rank | Configurations passed |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 12 | 15 | 6 | 8 | 9 | 11/11 |
| 5 | 30 | 33 | 15 | 17 | 18 | 11/11 |
| 7 | 56 | 59 | 28 | 30 | 31 | 11/11 |
| 11 | 132 | 135 | 66 | 68 | 69 | 11/11 |

**Reproduction:** Label (x,y) by p*x+y. Generate lines in order x=0,...,p-1, followed by y=m*x+b for m,b=0,...,p-1 with b varying fastest. Use Python random.Random(20261201), shared across primes in the order above. For the first case per p choose L=x=0, a=0, b=p, v=1. For the next ten choose L=rng.choice(lines), a=rng.choice(sorted(L)), b=rng.choice(sorted(set(range(p*p))-L)), v=rng.choice(sorted(L-{a})). The code uses this extra restriction on v only for replay, not for the proof. Form B by permuting a,b in each line, set w=p*p and U=range(w+1,p*p+p), append C in the order given above. For modular rank form rows indexed by edges, columns by vertices, pivot on nonzero residues, normalize with pow(pivot,-1,p), eliminate below; compare both base ranks, rank(B+[L]), both augmented ranks, rank(C)=3, and rank of C restricted to new vertices=2. Compare Counter(pair for e in edges for pair in itertools.combinations_with_replacement(sorted(e),2)) for the two augmented edge lists. Check the functional witness by iterating (i,j) in F_p^2, taking the first with i*x+j*y constant on L and different at a,b. This reproduces the executed checks without third-party libraries. Rust was not available on PATH; documentation-only update.

**Limitations / untested:** No fixed-arity all-characteristic theorem, weighted or signed incidence law, asymptotic speedup, curve, key, discrete logarithm, or real target. No new conjecture, no independent verification, no repository CI. The theorem is a negative result about using a pairwise Gram projection as a universal rank certificate; not a claim about algorithms for finding relations. Do not automatically merge.


### Run 9: Integer Gram valuations bound rank ambiguity (2026-12-01)

**Status:** proved elementary finite-matrix bounds and executed exhaustive synthetic checks. Not a novelty or cryptanalytic performance claim. Prior charter runs 1–8 read, initial PR #6205 and preceding #6376 confirmed closed/merged. Bounded code/PR searches for Gram valuation and graph determinantal results did not identify this particular charter extension; repository-wide uniqueness not certified.

**Sources:** Thipworawimon and Jitman, *Hulls of Linear Codes Revisited with Applications*, https://arxiv.org/abs/1907.12026, describes the established Gram/hull identity; Bhowmick, Dalai and Mesnager, https://doi.org/10.1007/s10623-025-01757-y (online December 2025), states it in Proposition 2.1 for generator matrices. Stanley, *Smith Normal Form in Combinatorics*, https://arxiv.org/abs/1602.00166, is background on integral invariants. The following proof is self-contained. Original abstracts of Cooper, Frieze and Pegden, https://doi.org/10.37236/8092 (independent uniform fixed-weight binary columns), Bresler et al., https://proceedings.mlr.press/v291/bresler25a.html (iid hyperedge projection recovery), and Diem, https://arxiv.org/abs/math/0606607 (restricted cyclic higher-genus class group and bounded-degree plane model), checked again; these probabilistic or curve-family results do not assert numerical rank laws for arbitrary unsigned hypergraphs. No full proof audits.

**Proof:** Let N be an n-by-m integer matrix, G=N N^T, R=rank_Q(N)=rank_Q(G), r=rank_Fp(N), s=rank_Fp(G). Equality of rational ranks follows from positive definiteness over the reals. Let D be the positive gcd of the nonzero R-by-R principal minors of G (D=1 for R=0); at least one exists because a rationally independent subset of R rows of N has a positive definite Gram matrix. Write v=v_p(D).

Every R-by-R minor of N is divisible by p^(R-r): over the integers, Smith normal form of such a square submatrix has at most r diagonal entries not divisible by p, so its determinant has this divisibility (zero determinants included). Equivalently one can lift row elimination modulo p and factor p out of at least R-r rows. For any size-R row subset I, Cauchy–Binet expresses det(G[I,I]) as a sum of squares of the R-by-R minors of N with rows I. Every term is divisible by p^(2(R-r)), and therefore so is D. Hence r >= R-floor(v/2).

Separately the row space W of N modulo p has dimension r in F_p^m. The dot product on the ambient space is nondegenerate in all characteristics. The rank of its restriction to W is s (choose an independent row basis, express every original row in that basis and use the resulting full-column-rank coefficient matrix). Its radical W intersect W^perp has dimension r-s and is contained in W^perp, which has dimension m-r. Thus r-s <= m-r, or r <= floor((m+s)/2). Together:
 
    max(s, R-floor(v/2)) <= r <= min(R, floor((m+s)/2)).

In particular v=0 or 1 implies r=R; a drop in incidence rank requires at least a square factor in the common maximal principal Gram minor divisor. A modular Gram rank drop alone does not imply a rank drop in N. For two equal integer Gram matrices with the same column count, both ranks must lie in the same interval, but interval endpoints need not coincide. This is only a necessary constraint, not a claim that all ranks in the interval are realizable or that it is a complete invariant.

**Executed synthetic census:** all 2^10=1024 labeled simple 3-uniform hypergraphs on five vertices, including the empty graph (the full independent edge-inclusion probability space at inclusion probability 1/2). Local Python 3.13.5 standard library. Independently compute rational rank of N with Fraction elimination, maximal principal Gram minors by signed permutation expansion, and modular ranks of N and G by elimination. Assert equality of rational rank and maximal nonzero principal minor order, nonnegativity of all principal determinants inspected, and interval containment and square-divisibility for all 5120 hypergraph-field cases. All passed.

| Field | Incidence rank drop from R | Gram rank below incidence rank | Singleton interval | Non-singleton interval | v <= 1 |
|---|---:|---:|---:|---:|---:|
| F2 | 0 | 421 | 619 | 405 | 619 |
| F3 | 548 | 206 | 668 | 356 | 476 |
| F5 | 0 | 60 | 1024 | 0 | 1024 |
| F7 | 0 | 0 | 1024 | 0 | 1024 |
| F11 | 0 | 0 | 1024 | 0 | 1024 |

The lower bound strictly exceeded s in 91, 206, 60, 0, 0 cases respectively. The upper bound was strictly below R in 0, 192, 0, 0, 0 cases respectively. These are exact finite counts, not asymptotic or cryptographic sampling estimates. A non-singleton interval need not correspond to an actual pair of equal-Gram hypergraphs with differing rank. For an actual witness, re-evaluated the two six-vertex seven-edge hypergraphs from Run 5: both have R=6 and D=144, v_2(D)=4 and s=5. Both lie in the interval [5,6], and their respective ranks are 6 and 5. Thus even the full integer Gram valuation and dimension bounds cannot resolve that particular ambiguity; the interval is attained at both ends there.

**Reproduction:** Enumerate the lexicographically ordered triples of range(5) and all bit masks 0..1023. N[i,j]=1 iff vertex i belongs to selected edge j. Form G by row dot products over integers. Compute rank of N over rationals using Fraction Gaussian elimination. For k from 5 down to 0, compute every principal k-by-k determinant of G using the sum over permutations with sign from inversion parity; the empty determinant is 1. At the first k with nonzero determinant assert k=R and take the gcd of those determinants (zeros can be included). For each p in {2,3,5,7,11}, compute ranks with modular Gaussian elimination, pivot inverse pow(pivot,-1,p), compute v by repeatedly dividing D by p, calculate the displayed interval, assert containment and v>=2*(R-r), and tally the table predicates. Repeat for the two Run 5 edge lists on six vertices. Executed locally, documentation-only change; rustc unavailable on PATH. No repository CI or independent replay executed.

**Negative result / limitations:** This is a mathematical consistency bound for synthetic incidence data, not a replacement for checking rank, not a proof about algebraically generated relations, and not a claim of any computational advantage. The fixed-arity all-characteristic equal-Gram question from Run 8 remains open in this investigation. No conjecture, deployed curve, real key, discrete logarithm, novel attack or automatic merge.


### Run 10: Complement Laplacian rank in characteristic dividing vertex count (2026-12-01)

**Status:** elementary exact graph-theoretic proof, negative result and exhaustive synthetic validation. No claim of novelty or cryptanalytic advantage. Read charter runs 1–9; initial PR #6205 and latest PR #6384 confirmed closed/merged. Bounded repository PR searches for Laplacian complement and complement rank-one found #6346 (edgewise hypergraph complement trades, a different operation), but no matching simple-graph Laplacian census. Repository-wide uniqueness not certified.

**Literature:** Cooper, Frieze and Pegden (2019), https://doi.org/10.37236/8092, analyzes independent uniformly sampled fixed-weight binary incidence columns, not graph Laplacians. Bresler et al. (2025), https://proceedings.mlr.press/v291/bresler25a.html, studies probabilistic reconstruction from projections of iid hypergraphs. Diem (2006), https://arxiv.org/abs/math/0606607, gives a restricted fixed-genus class-group complexity theorem, requiring a bounded-degree plane model and cyclic degree-zero class group. Wood (2017), https://doi.org/10.1090/jams/866, studies asymptotic sandpile group distributions for Erdos–Renyi graphs; Hodges, https://arxiv.org/abs/2311.07078, extends this to groups equipped with their pairings. Grone, Merris and Sunder (1990), https://doi.org/10.1137/0611016, provides spectral graph Laplacian background. Original publisher/author abstracts inspected, not full proof audits. None of these results is needed for the elementary finite-field proof below. The graph sandpile group is not an algebraic curve Jacobian.

**Proof:** For a labeled simple graph G on n>=2 vertices, let L be its ordinary integer Laplacian and Lc the Laplacian of its simple-graph complement (edge set complement in the complete graph, not edgewise hyperedge complementation). Write u for the all-ones vector and J=u u^T. Adding the two Laplacians gives nI-J, by inspection of diagonal degrees and off-diagonal entries. Over F_p when p divides n, Lc=-(L+J). Consequently the rank difference Delta=rank(Lc)-rank(L) belongs to {-1,0,1}. The following criterion is exact:

- Delta=+1 if u is not in im(L).
- Otherwise choose any solution x of Lx=u. Delta=-1 if 1+u^T x=0 in F_p.
- In the remaining case Delta=0.

To prove the first case, symmetry gives im(L)=(ker L)^perp under the nondegenerate coordinate dot product, including in characteristic two. If u is outside the image, any z satisfying (L+J)z=0 must satisfy u^T z=0 and Lz=0. The functional u^T is nonzero on ker L, so the new kernel has dimension exactly one less. If u is inside the image, symmetry implies that u^T x is independent of the choice of solution. Factor L+J=L(I+x u^T). The latter factor is invertible when 1+u^T x is nonzero (direct rank-one inverse). Otherwise its image is ker(u^T), a codimension-one hyperplane containing ker L. Restricting L to that hyperplane drops its rank by precisely one. This proves the criterion in every prime characteristic dividing n. It uses no real spectral argument.

**Negative result:** Connectedness of both G and its complement does not force equal modular Laplacian ranks. For n=6, p=3, take edges {01,03,04,05,12}; G and its complement are both connected. The ranks are 5 and 4, respectively, and both oriented incidence matrices have rank 5 by Run 2. Reversing the pair changes the sign of Delta. The restriction p|n is essential to the universal rank-gap bound: for an empty graph and its complete complement when p does not divide n, the ranks are 0 and n-1, respectively.

**Executed census:** Python 3.13.5 standard library; rustc not on PATH. Enumerated all labeled simple graphs for n=4,5,6 (33,856 distinct labeled graphs across these sizes), and for n=6 evaluated both p=2 and p=3, giving 66,624 graph-field cases. Each row is the complete uniform G(n,1/2) space, counted with G and its complement as separate labeled inputs. Constructed L and Lc independently from edge sets, verified L+Lc=nI-J over integers, computed both ranks by exact modular row reduction, and tested the three-way prediction via the augmented system [L|u]. All cases passed. Independently determined connectedness by reachable-vertex expansion.

| n | p | Delta=-1 | Delta=0 | Delta=+1 | Both connected: -1 / 0 / +1 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 2 | 23 | 18 | 23 | 0 / 12 / 0 |
| 5 | 5 | 296 | 432 | 296 | 0 / 432 / 0 |
| 6 | 2 | 11119 | 10530 | 11119 | 5400 / 9840 / 5400 |
| 6 | 3 | 10944 | 10880 | 10944 | 5040 / 10560 / 5040 |

Complementation is a bijection reversing the rank difference, explaining the exact symmetry in each row, including when conditioned on both graphs being connected. The zero off-center counts for n=4,5 under this condition are finite observations, not general theorems. For the first connected-pair witness of each attained Delta in each row (eight witness pairs total), independently enumerated all vectors in F_p^n for both Laplacians and checked kernel cardinality = p^(n-rank); all sixteen checks passed. For the displayed n=6,p=3 negative witness the respective kernel cardinalities are 3 and 9. These are finite exact counts, not Monte Carlo estimates.

**Reproduction:** For (n,p)=(4,2),(5,5),(6,2),(6,3), list unordered pairs of range(n) lexicographically and enumerate masks 0..2^choose(n,2)-1. Selected edges form G and unselected edges form its complement. Start each Laplacian at zero; for edge ij increment ii and jj and decrement ij and ji. RREF over F_p uses the first available nonzero pivot in each column, scales by its modular inverse and eliminates every other row. Rank is the pivot count. For [L|u], a pivot in its last column means inconsistency; otherwise set free variables to zero, set each pivot variable to the corresponding augmented entry, assert Lx=u and apply the scalar criterion above. Tally Delta for all graphs and separately when both reachability tests cover every vertex. For each attained Delta in the connected-pair subset, record the first mask and count all kernel vectors by direct matrix-vector multiplication on each side. Assert the complement symmetry and counts above. Documentation-only change; no new executable committed, no CI run.

**Limitations / untested:** No claim about the distribution of actual relation matrices, large random graphs, weighted incidence, arbitrary hypergraph complements, or an algorithmic acceleration. No new conjecture; larger-n behavior, independent external replay, and repository CI remain untested. No deployed curve, key, discrete logarithm or real target used. Do not automatically merge.


### Run 11: Complement Laplacian kernel decomposition at coprime moduli (2026-12-01)

**Status:** proved elementary finite-module identity, negative witness and exhaustive synthetic validation. No novelty or cryptanalytic acceleration claim. Read charter runs 1–10; initial PR #6205 and latest #6389 confirmed closed/merged. Bounded PR searches for complement Laplacian kernel product, coprime and rank returned only #6389 or no matches. Repository-wide uniqueness not certified.

**Literature:** Grone, Merris and Sunder, *The Laplacian Spectrum of a Graph* (1990), https://doi.org/10.1137/0611016, studies spectra and graph modifications; Wood, *The distribution of sandpile groups of random graphs* (2017), https://doi.org/10.1090/jams/866, studies limiting sandpile group distributions of Erdos–Renyi graphs. Cooper, Frieze and Pegden (2019), https://doi.org/10.37236/8092, studies independent uniform fixed-weight binary incidence columns. Diem, https://arxiv.org/abs/math/0606607, gives a restricted fixed-genus class-group complexity theorem with bounded-degree plane model and cyclic degree-zero class group hypotheses. Original author/publisher abstracts inspected, not full proof audits. These results are not invoked as finite-module rank theorems or as a law for algebraically generated relations; a graph sandpile group is not an algebraic curve Jacobian.

**Proof:** Let G be a simple graph on n>=2 vertices, with integer Laplacian A, and let B be its complement's Laplacian. Work over R=Z/mZ, m>=2, with gcd(n,m)=1. Let u be the all-ones vector, J=u u^T. By Run 10, A+B=nI-J, and both matrices kill u and preserve the zero-sum submodule W={x:u^T x=0}. They commute since AJ=JA=0. Every vector decomposes uniquely into its constant part n^(-1)(u^T x)u and its zero-sum part. On W, A+B=nI. For x in ker(AB|W), write x=n^(-1)Bx+n^(-1)Ax. The first summand is in ker(A|W), the second in ker(B|W), using commutation. Their intersection is zero because A+B=nI is invertible on W. Conversely every vector in either kernel is killed by AB. Thus

    ker(AB|W) = ker(A|W) direct_sum ker(B|W).

In the full module, each kernel contains the same rank-one free constant submodule. Therefore the exact cardinality identity is

    |ker A| |ker B| = m |ker(AB)|.

It holds over composite moduli as well as fields, without diagonalizability. In particular over F_p with p not dividing n,

    rank(A)+rank(B) = n-1+rank(AB).
    (n-1-rank(A))+(n-1-rank(B)) <= n-1.

This complements Run 10, which addressed p dividing n. No use of real spectral decomposition is necessary. The coprimality assumption is essential: for the empty graph on three vertices over F3, A=0 and B=-J, so ranks are 0 and 1, while rank(AB)=0; the asserted field identity fails.

**Negative result:** Complementation does not force at least one graph to have maximal Laplacian rank even when both graphs are connected and p does not divide n. On five vertices take edges {01,02,04,12,13} and their simple-graph complement. Over F3 both ranks are 3 (rather than 4), and the product rank is 2. Independently enumerate all 3^5 vectors: each individual kernel has cardinality 9 and the product kernel cardinality 27. A second connected-pair witness over F5 on six vertices uses edges {03,04,05,13,15,23,24}; ranks are 4,4,3 and independently counted kernels have sizes 25,25,125. These examples disprove the inference that complementary connectivity plus the coprimality condition certifies at least one maximal numerical rank.

**Executed field census:** Python 3.13.5 standard library, exact modular elimination. Enumerated all labeled simple graphs at each listed size (uniform G(n,1/2) space), constructed both Laplacians independently from complementary edge sets, computed their integer matrix products in both orders, asserted equality and the field rank identity and rank(A+B)=n-1, and checked symmetry of the joint deficiency histogram. Both-connected counts used a separate reachability test.

| n | p | Graph-field cases | Both connected | Both connected and both ranks deficient |
|---:|---:|---:|---:|---:|
| 4 | 3 | 64 | 12 | 0 |
| 4 | 5 | 64 | 12 | 0 |
| 5 | 2 | 1024 | 432 | 0 |
| 5 | 3 | 1024 | 432 | 60 |
| 5 | 7 | 1024 | 432 | 0 |
| 6 | 5 | 32768 | 20640 | 360 |

All 35,968 graph-field cases passed. Zero counts are finite observations only. Separately evaluated every vector modulo 4 for every graph on 3 vertices (8 graphs), and modulo 9 for every graph on 4 vertices (64 graphs), counting kernels of A, B and AB by direct modular matrix-vector multiplication. All 72 ring cardinality checks passed, including 24 cases modulo 9 where both individual kernel sizes exceed 9 (not conditioned on connectivity). Direct enumeration also verified the six kernel counts in the two field witnesses. No new executable committed; rustc was not on PATH.

**Reproduction:** For each listed n, order the unordered pairs of range(n) lexicographically and enumerate every edge mask. Construct A and B separately by incrementing the two endpoint diagonal entries and decrementing the two off-diagonal entries for each selected edge (unselected for B). Compute AB and BA by integer dot products. For field rank, reduce entries modulo p, pivot on a nonzero entry in each successive column, normalize by pow(pivot,-1,p), eliminate below and count pivots. Assert the stated identity and rank(A+B)=n-1. For each graph, count reachability by iterating expansion from vertex 0 until stable. Tally the two connectivity predicates, the two rank deficiencies, and the joint histogram; assert that the joint histogram equals its transpose. For the two composite-modulus rows and the two explicit field witnesses, enumerate itertools.product(range(m),repeat=n), count vectors v with every row dot product zero mod m for each of A,B,AB, and assert the cardinality identity. This reproduces the exact executed census with no third-party libraries.

**Limitations / untested:** The field result is a finite-dimensional identity and the ring result a kernel cardinality identity, not a distribution theorem or a replacement for direct rank verification. Moduli not coprime to n require separate treatment. Larger graphs, weighted graphs, arbitrary hypergraph projections, actual relation distributions, independent replay and repository CI remain untested. No conjecture, curves, keys, discrete logarithms, deployed targets, algorithmic speedup or automatic merge.


### Run 12: Complement Laplacian power kernels and zero Jordan blocks (2026-12-01)

**Status:** proved elementary finite-module identity and field similarity criterion; executed synthetic checks. No novelty or cryptanalytic performance claim. Read charter runs 1–11; initial #6205 and preceding #6393 confirmed closed/merged. Bounded PR searches for Laplacian Jordan, complement power kernels and open graph Laplacian work returned no matches. Repository-wide uniqueness not certified.

**Literature:** Grone, Merris and Sunder, *The Laplacian Spectrum of a Graph* (1990), https://doi.org/10.1137/0611016, studies Laplacian spectral multiplicities and graph modifications. Klee and Stamps, *Eigenvalues of Graph Laplacians via Rank-One Perturbations*, https://arxiv.org/abs/2008.01669, studies spectral consequences of rank-one perturbations; the present argument instead uses modular matrix identities and does not assume diagonalizability. Cooper, Frieze and Pegden, https://arxiv.org/abs/1806.04988, studies iid fixed-weight binary columns; Bresler et al., https://proceedings.mlr.press/v291/bresler25a.html, studies iid random hypergraph projection recovery, including pair multiplicities. Diem, https://arxiv.org/abs/math/0606607, states a fixed-genus expected complexity theorem for bounded-degree plane models with cyclic degree-zero class groups. The original author/publisher abstracts were inspected, not full proof audits. None of these probabilistic or curve-family results supplies a numerical rank law for arbitrary relation matrices.

**Proof:** Let A and B be integer Laplacians of a simple graph and its complement on n>=2 vertices. Let u be the all-ones vector and J=u u^T. Work over any commutative ring R in which n=0 (in particular Z/mZ when m divides n). A+B=-J, AJ=JA=0, and J^2=nJ=0. Consequently AB=-A^2, and for every k>=2,

    B^k=(-1)^k A^k.

This is an equality of matrices, not just ranks. In particular all power kernels and images agree for k>=2, over composite moduli as well as fields. It extends Run 10's first-power rank bound and complements Run 11's coprime kernel result. It does not assert equality at k=1.

Over F_p with p dividing n, write r_k=rank(A^k), s_k=rank(B^k), r_0=s_0=n. Let delta=s_1-r_1, which is in {-1,0,1} by Run 10. For any matrix the number b_k of Jordan blocks at eigenvalue zero of exact size k is r_(k-1)-2r_k+r_(k+1): each zero block of size t contributes max(t-k,0) to rank at power k, and the invertible primary part contributes a constant. Nilpotent blocks are defined over the base field. Thus for B versus A the changes in counts are -2 delta for size one, delta for size two, and zero for every size >=3. Complementation may replace two one-blocks by a single two-block or vice versa, but cannot alter any longer zero chain.

Moreover the Fitting decompositions into ker(A^n) and im(A^n), and into ker(B^n) and im(B^n), agree since n>=2. On the common invertible part J annihilates the image of A, hence -B=A there. On the common nilpotent part the Jordan counts above determine similarity. Therefore A and -B have the same characteristic polynomial and are similar over F_p if and only if their first-power ranks agree. This proof needs no splitting field for nonzero eigenvalues.

**Negative result:** A real-symmetric Laplacian's diagonalizability cannot be transferred to finite characteristic merely from symmetry or connectivity. In fact, if p divides n and rank(A)=n-1, then ker(A)=span(u); symmetry implies im(A)=ker(A)^perp, and u^T u=n=0 gives u in im(A). Thus there is a nonzero vector in ker(A) intersect im(A), so rank(A^2)<rank(A), and the unique zero Jordan block has size at least two. For a stronger explicit witness, on four vertices use edges {01,03,12} (a path), over F2. Both it and its complement are connected. Their ranks from powers zero through four are (4,3,2,1,0), so each is nilpotent with a single size-four block despite maximal first-power rank. A six-vertex F2 connected-pair witness with edges {02,03,04,13,24,35} has rank sequences (6,5,4,4,4,4,4) and (6,4,4,4,4,4,4), hence identical higher powers but different zero-block partitions (2) and (1,1). These are finite mathematical counterexamples to inferring first-power rank or diagonalizability from higher-power data alone.

**Executed validation:** Python 3.13.5 standard library, exact modular arithmetic. Enumerated all labeled simple graphs on four and five vertices for the fields shown (the full uniform G(n,1/2) spaces). On six vertices sampled 2048 distinct edge masks uniformly without replacement for each field, using a shared fixed-seed RNG. For each graph constructed both Laplacians independently, multiplied each by its own base matrix repeatedly, compared each entry of B^k with (-1)^k A^k for 2<=k<=n, independently computed modular ranks, recovered the zero-block counts from rank differences, and asserted the rank-gap, nonnegative block counts, predicted block changes and maximal-rank nonsemisimplicity for both sides. Connectivity used independent reachability. All 5184 graph-field cases passed.

| n | p | Graphs checked | Both connected | Both connected, ranks differ | Both connected, both zero eigenvalues nonsemisimple | Both connected, zero chain >=3 |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 64 | 12 | 0 | 12 | 12 |
| 5 | 5 | 1024 | 432 | 0 | 432 | 192 |
| 6 | 2 | 2048 | 1286 | 677 | 743 | 549 |
| 6 | 3 | 2048 | 1324 | 624 | 700 | 102 |

First-side maximal rank counts were 28, 650, 861, 980 respectively; all met the nonsemisimplicity criterion. The first two rows are exhaustive and the latter two finite samples, not asymptotic estimates. A separate composite-ring check enumerated all 64 graphs on four vertices modulo 4, compared the actual matrix powers for k=2,3,4, and enumerated all 4^4 vectors for each power on both sides. All 49152 paired kernel membership comparisons passed. Similarity and characteristic polynomial claims are proof-derived, not separate computational tests.

**Reproduction:** Use Python itertools.combinations(range(n),2) in lexicographic order, and each integer mask's bit i to select pair i. Use rows (n,p)=(4,2),(5,5),(6,2),(6,3) in that order; for n<=5 iterate all masks; for n=6 use rng.sample(range(1<<15),2048) with one shared random.Random(20261201) across the two sample calls. For each mask construct A and B from selected and unselected edges respectively, adding 1 to each endpoint diagonal and -1 to symmetric off-diagonals. Starting from P=A,Q=B, compute P=P*A and Q=Q*B mod p successively through power n using ordinary dot products. Compare Q with (-1)^k P. For rank use modular row elimination with first available nonzero pivot, pow(pivot,-1,p) to normalize, and elimination below. Start each rank list at n, append ranks through power n and duplicate the final rank once (Fitting stabilization). For each i=1..n compute b_i=r_(i-1)-2r_i+r_(i+1) and the complementary counterpart; assert the change vector is (-2 delta,delta,0,...,0). For either side with rank at power one n-1, assert rank at power two is strictly smaller. Count both connected by expanding the reachable set from vertex zero in each edge set, and among these tally unequal first ranks, both strict first-to-second rank drops, and any positive b_i for i>=3. For the composite check repeat all four-vertex masks modulo 4, compare signed matrix powers for k=2..4, and enumerate itertools.product(range(4),repeat=4) to compare the Boolean predicate that every row dot product vanishes for P and Q. This reproduces the executed census with no dependencies. Rust compiler not available on PATH; documentation-only change.

**Limitations / untested:** This is a finite algebraic consistency result, not a distribution theorem for actual relation matrices or a claim that graph rank can be inferred from connectivity. Nondividing, noncoprime composite moduli, weighted graphs, arbitrary hypergraph projections, independent replay and repository CI remain untested. No conjecture, elliptic curve, real key, discrete logarithm, deployed target, attack algorithm or acceleration. Do not automatically merge.

### Run 13: Prime-power kernel counts distinguish equal-tree-count, equal-rank graphs (2026-12-01)

**Status:** proved elementary Smith-form identity, discriminating finite counterexample and executed synthetic validation. No novelty or cryptanalytic performance claim. Read charter runs 1–12; initial PR #6205 and preceding #6398 confirmed merged. Bounded PR searches for "prime-power" "Laplacian" and "critical group" "graph" found no matching PR; repository-wide uniqueness is not certified. Shared research-KB/Conductor and full repository CI not available in this runtime; fallback charter and original publications.

**Literature:** Ducey, Hill and Sin, *The critical group of the Kneser graph on 2-subsets of an n-element set* (2018), https://doi.org/10.1016/j.laa.2018.02.005, Section 2.1 gives the critical-group/Smith-normal-form correspondence; original publisher section inspected. Cooper, Frieze and Pegden, *On the Rank of a Random Binary Matrix* (2019), https://doi.org/10.37236/8092, derives asymptotic rank estimates for independently sampled fixed-weight binary columns; Cooper and Frieze (2022), https://doi.org/10.1137/21M1467572, studies a distinct r-out model. Bresler et al. (COLT 2025), https://proceedings.mlr.press/v291/bresler25a.html, concerns iid hypergraph reconstruction with and without pair multiplicities. Diem (2006), https://arxiv.org/abs/math/0606607, states a restricted fixed-genus class-group theorem with bounded-degree plane models and cyclic degree-zero class groups. Original abstracts checked for the latter papers, not full proof audits. A graph critical group is not an algebraic-curve Jacobian or a model for arbitrary algebraic relation coefficients.

**Proof:** For a connected simple graph on n vertices, let L be its integer Laplacian and D the reduced Laplacian obtained by deleting the final row and column. The row and column sums of L vanish; adding all other rows to the final row and all other columns to the final column yields D direct_sum [0] by unimodular operations. The Smith form of D has positive diagonal entries d_1,...,d_(n-1); their product equals the spanning-tree count tau by the matrix-tree theorem. Fix a prime p and let a_i=v_p(d_i). Unimodular transformations remain invertible modulo p^k. Multiplication by d_i modulo p^k has exactly p^min(k,a_i) elements in its kernel, so, defining h(0)=0,

    h(k)=log_p |ker(D mod p^k)| = sum_i min(k,a_i).
    |ker(L mod p^k)| = p^k |ker(D mod p^k)|.
    h(k)-h(k-1) = #{i:a_i>=k}.
    2h(k)-h(k-1)-h(k+1) = #{i:a_i=k}.

Thus the entire p-primary invariant-factor profile is determined by the sequence of reduced kernel cardinalities, which stabilizes at v_p(tau); field rank supplies only h(1)=n-1-rank_Fp(L). This is a known consequence of Smith normal form, independently derived here. It is not the same as the matrix-power kernel profiles in Run 12: L^k mod p and L mod p^k are different constructions.

**Negative result / exact witness:** On six vertices take the two nine-edge graphs A={02,03,04,05,12,13,14,15,23} and B={01,03,04,05,12,15,23,24,34}. Both are connected and have tau=64 and rank_F2(L)=3. Their reduced Smith diagonals are respectively (1,1,1,8,8) and (1,1,1,2,32); critical groups are Z/8 x Z/8 and Z/2 x Z/32. All odd-prime ranks are five for both, since tau has no odd prime divisor. Therefore even the tuple (n,edge count,tau,rank_Fp(L) for every prime p) does not determine the integral critical group. Independently count reduced kernels by setting the final coordinate to zero and requiring every Laplacian row to vanish modulo 2,4,8. Counts for A are (4,16,64) and for B (4,8,16). Separate spanning-tree enumeration by reachability among all five-edge subsets gives 64 for each. These direct checks do not require trusting the Smith-form implementation.

**Executed finite validation:** Python 3.13.5, SymPy 1.14.0. For n=6 enumerate all 32768 labeled simple graphs (uniform G(6,1/2) space); for n=7 sample 8192 distinct masks uniformly without replacement with random.Random(20261201). Compute reduced determinant by exact fraction-free elimination, retain connected graphs (nonzero determinant), compute full binary Laplacian rank by XOR elimination. A candidate bucket for ambiguity must have deficiency c=n-1-rank >=2 and v_2(tau)>=c+2: positive integer partitions of the valuation into c parts are unique when c<=1 or the valuation is c or c+1. For eligible graphs calculate reduced Smith form over ZZ, assert product of diagonal entries equals tau and the number and sum of positive 2-adic valuations equal c and v_2(tau). Bucket by (edge count,tau,binary rank), retaining the set of distinct positive valuation tuples.

| n | Graphs checked | Connected | Binary-rank deficient among connected | Eligible Smith checks | Eligible buckets | Buckets with distinct profiles |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 32768 | 26704 | 12816 | 1500 | 12 | 1 |
| 7 | 8192 | 7352 | 3870 | 493 | 62 | 6 |

All 1993 Smith-form consistency checks passed. The six-vertex witness is the first mixed bucket (edge count 9,tau 64,rank 3) in lexicographic edge-bit-mask enumeration. The seven-vertex counts are seeded sample observations, not population estimates. No claim that buckets identified in the sample exhaust the larger graph space.

**Reproduction:** Order unordered pairs of range(n) lexicographically, select pair i if bit i is set. Use range(1<<15) for n=6 and random.Random(20261201).sample(range(1<<21),8192) for n=7. Construct L by adding one to endpoint diagonals and subtracting one from symmetric off-diagonals. D=[row[:-1] for row in L[:-1]]. Compute its exact Bareiss determinant (row swaps if a pivot vanishes, zero if no pivot remains); compute rank_F2 by encoding each row as a binary mask and repeatedly XORing a stored pivot at its highest set bit, storing a new pivot if none exists. For eligible graphs call sympy.matrices.normalforms.smith_normal_form(Matrix(D),domain=ZZ), use absolute diagonal entries, and tally the bucket keys and sorted positive valuations as above. For the displayed six-vertex masks 1022 and 5949, independently enumerate all five-edge subsets and test connectedness by reachable-set expansion from 0; enumerate product(range(m),repeat=5) for m in {2,4,8}, append a zero coordinate, and for each edge ij add v_i-v_j to coordinate i and its negative to j. Count vectors for which all six accumulated coordinates vanish modulo m. This second check ran independently and returned the reported tree and kernel counts. Documentation-only update; rustc was not on PATH.

**Limitations / untested:** This is a finite graph-arithmetic consistency result. No general rank law for algebraically generated relation matrices, weighted or signed graph experiments, larger-prime-power census, independent external reproduction, or repository CI. No new conjecture, curves, real keys, discrete logarithms, deployed targets, solver or acceleration. No PCC claim; do not automatically merge.


### Run 14: Rooted forest coefficients certify the length of a unique zero Jordan block (2026-12-01)

**Status:** proved an elementary specialization of established matrix-forest identities, negative witnesses and executed synthetic validation. No mathematical priority or cryptanalytic performance claim. Read current charter runs 1–13; initial PR #6205 and preceding #6402 confirmed merged; no open PR with "Graph index calculus" in its title returned by bounded search. Searches for rooted forest/Jordan, Wiener index/Laplacian and graph/forest coefficients did not identify this specific follow-up. Repository-wide uniqueness is not certified.

**Literature:** Chebotarev and Shamis, *Matrix-Forest Theorems*, https://arxiv.org/abs/math/0602575 (original author abstract; revised manuscript, not assumed peer reviewed), and Chebotarev and Agaev, *Forest matrices around the Laplacian matrix* (2002), https://doi.org/10.1016/S0024-3795(02)00388-9 (publisher abstract), provide established forest and Laplacian connections. Cooper, Frieze and Pegden (2019), https://doi.org/10.37236/8092, estimates rank for independent uniformly sampled fixed-weight binary columns; Bresler et al. (2025), https://proceedings.mlr.press/v291/bresler25a.html, studies iid hypergraph projection recovery. Gaudry, Thomé, Thériault and Diem (2007), https://doi.org/10.1090/S0025-5718-06-01900-4 (original article abstract available via indexed author text), distinguish a heuristic large-prime graph variant from a restricted analyzable variant. These models do not imply a distribution for arbitrary algebraic relation matrices. No full independent proof audit of the publications; the following argument is self-contained.

**Proof:** Let L be the integer Laplacian of a connected simple graph on n vertices. Define F_j as the sum over all spanning forests with j connected components of the product of their component sizes; equivalently count such forests with one distinguished root per component. Then det(tI+L)=sum_{j=1}^n F_j t^j. To see this directly, write L=BB^T using oriented incidence B and apply Cauchy–Binet to [B I] diag(I,tI) [B I]^T. A selected n-column minor consists of n-j edge columns and j unit columns. A cycle makes the edge columns dependent; otherwise these edges form a forest with j components. The minor is zero unless there is precisely one chosen unit column in each component (the sum of coordinates of edge columns in that component vanishes). With one root per component the determinant has absolute value one by successive nonroot-leaf expansion. Each forest contributes its product of component sizes, proving the identity over the integers and hence after reduction modulo every prime.

Assume p does not divide the spanning-tree count tau. By Run 2, rank_Fp(L)=n-1; its zero eigenspace has dimension one. Consequently its zero-primary part is one Jordan block of length h, with h equal to the order of vanishing at t=0 of det(tI+L) modulo p. Thus

    h = min{j>=1 : F_j != 0 mod p},
    rank_Fp(L^k) = n - min(k,h), k>=0.

In particular F_1=n*tau. If p divides n, h>=2; h>=3 iff F_2 is divisible by p. This is a combinatorial refinement of Run 12's maximal-rank nonsemisimplicity statement. For trees tau=1, and F_2 is the Wiener index W (sum of shortest-path distances over unordered vertex pairs): deleting edge e leaves components of sizes s_e and n-s_e, and precisely that many pairs have a path crossing e. Hence h>=3 iff p divides W when p divides n. No assumption of diagonalizability enters this argument. For p dividing tau, the least nonzero coefficient still measures the total dimension of the zero-primary part, but does not specify its individual block lengths.

**Negative result / exact witnesses:** The four-vertex star and path have identical n, edge count, tree count one, trivial critical groups, and first-power Laplacian rank three over F2 (indeed rank n-1 over every prime). Yet their rooted-forest coefficient lists (F_1,...,F_4) are (4,9,6,1) and (4,10,6,1), giving zero-block lengths two and four respectively. Their rank sequences for powers 0..4 are (4,3,2,2,2) and (4,3,2,1,0). Even the integral critical group cannot universally determine the finite-field matrix-power profile. Moreover W modulo p can certify h>=3 but does not determine h: the eight-vertex tree with edges {02,13,24,35,36,23,27} has (F_1,...,F_8)=(8,58,162,229,176,72,14,1), hence h=4 over F2. The eight-vertex path has (8,84,252,330,220,78,14,1), hence h=8. Both have W even, tau=1, and the same rank n-1 over every prime. Both eight-vertex coefficient and power-rank witnesses occurred in the executed sample.

**Executed validation:** Python 3.13.5 standard library, rustc not on PATH. Enumerated all labeled trees on n=4 and n=6 by Prüfer sequences; for n=8 sampled 1024 independently uniform Prüfer sequences with replacement (seed 20261201). For each tree, independently enumerate every edge subset (all are spanning forests), compute component sizes by union-find and accumulate F_j, construct its integer Laplacian and compute the ranks of successive powers by modular elimination. Compare the whole rank sequence with the coefficient-derived h. All 3632 tree-field cases passed, including every power from 1 through n and the check F_1=n. Distribution:

| n | p | Cases | h=2 | h=4 | h=6 | h=8 |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 16 | 4 | 12 | 0 | 0 |
| 6 | 2 | 1296 | 816 | 480 | 0 | 0 |
| 6 | 3 | 1296 | 1296 | 0 | 0 | 0 |
| 8 | 2 | 1024 | 434 | 265 | 149 | 176 |

The first three rows are exhaustive; the fourth is a seeded sample with possible duplicates, not an asymptotic estimate. Absence of other block lengths in these samples is not asserted to hold generally.

**Reproduction:** For n=4,6 use itertools.product(range(n),repeat=n-2); for n=8 use r=random.Random(20261201), then 1024 tuples of n-2 calls to r.randrange(n). Decode Prüfer sequences by starting every degree at one and incrementing the degree of each sequence label; for each label join it to the smallest current degree-one vertex and decrement both degrees; finally join the remaining two degree-one vertices. Iterate masks 0..2^(n-1)-1 in the resulting edge order. Reset the union-find partition for each mask; join selected endpoints, count vertices by final representative, increment F[number of components] by the product of component sizes. Take the smallest index with F[index] nonzero modulo p. Build L by adding 1 to endpoint diagonals and -1 to symmetric off-diagonal entries for each edge. Start P=L, multiply P by L modulo p repeatedly through power n. Compute rank at every power by forward modular Gaussian elimination (first available nonzero pivot, normalize by pow(pivot,-1,p), eliminate below); assert the ranks equal n-min(k,h) for k=0..n, assert F_1=n, and tally h. Documentation-only change; no new Rust source and no CI run.

**Limitations / untested:** The proof applies to general connected simple graphs with p not dividing tau, but only trees were used in the executed census. Graphs with p dividing tau can have multiple zero blocks and are not covered by the single-block formula. No new conjecture, no curves, real keys, discrete logarithms, deployed targets, rank law for actual relation streams, solver optimization or asymptotic acceleration. Independent replication and repository CI remain untested. Do not automatically merge.


### Run 15: Binary Laplacian Jordan parity and limits of complete modular forest polynomials (2026-12-01)

**Status:** Proved elementary parity constraints and a discriminating finite counterexample; synthetic validation executed. Initial #6205 and preceding #6406 verified merged. Reviewed current charter and previous results (runs 1–14). Bounded PR searches for open "Graph index calculus", forest/Jordan and Laplacian/characteristic polynomial found only preceding #6406 or no matches. Repository-wide uniqueness is not certified.

**Literature:** Chebotarev and Agaev, *Forest matrices around the Laplacian matrix* (2002), https://doi.org/10.1016/S0024-3795(02)00388-9, and Chebotarev and Shamis, *Matrix-Forest Theorems*, https://arxiv.org/abs/math/0602575, provide the rooted-forest polynomial background. Cooper, Frieze and Pegden, *On the Rank of a Random Binary Matrix* (2019), https://doi.org/10.37236/8092, studies iid uniform fixed-weight binary columns and the asymptotic 2-core rank law. Bresler et al., *Partial and Exact Recovery of a Random Hypergraph from its Graph Projection* (COLT 2025), https://proceedings.mlr.press/v291/bresler25a.html, studies iid hyperedge inclusion with and without pair multiplicities. Diem, https://arxiv.org/abs/math/0606607, gives a restricted fixed-genus class-group result under its bounded-degree plane model and cyclicity assumptions. Original publisher/author abstracts checked, not full proof audits. None of these rank/recovery results implies a law for arbitrary algebraic relation streams. The following argument is self-contained, with no claim of literature-wide novelty.

**Proof (all simple graphs, including disconnected):** Work over F2 and let L be the symmetric Laplacian on n vertices with L u=0 for the all-ones vector u. For every k>=1, L^(2k)=(L^k)(L^k)^T is symmetric and its diagonal entry i equals the sum of the squares of row i of L^k. Over F2 this is the row sum, hence zero. Thus L^(2k) is alternating and its rank r_(2k) is even (alternating bilinear forms have even rank by splitting off two-dimensional nonsingular blocks until the residual form vanishes). Let b_j count zero-primary Jordan blocks of size j. The rank differences give b_j=r_(j-1)-2r_j+r_(j+1), where r_0=n. Consequently b_1 is congruent to n modulo 2, and every b_j with odd j>=3 is even. In particular a single zero block must have length of the same parity as n. This strengthens Run 14 without assuming maximal Laplacian rank or diagonalizability.

Independently, the rooted-forest polynomial det(tI+L)=sum F_j t^j from Run 14 has F_j even whenever j and n have different parity: any odd contribution to F_j must be from a forest whose j component sizes are all odd, so their sum n is congruent to j modulo 2. Hence the entire polynomial modulo 2 is t^(n mod 2) times a square. The order of vanishing at zero determines the sum of all zero-block sizes, not their individual lengths.

**Negative result / exact witness:** Two connected six-vertex graphs, A with edges {01,02,03,04,12,14,35} (mask 8367), and B with edges {01,02,04,12,14,23,45} (mask 17067), each have seven edges, eight spanning trees, rank four over F2, rank five over every odd prime (Run 2), and the same integral critical group Z/8 (Run 13: exactly one even Smith invariant and product 8). Their integer rooted-forest coefficients F_1,...,F_6 are respectively (48,164,166,72,14,1) and (48,156,164,72,14,1). Both polynomials reduce to t^6 over F2. Yet A has zero blocks (4,2) and B has (3,3); their power ranks for k=0..6 are respectively (6,4,2,1,0,0,0) and (6,4,2,0,0,0,0). Thus even the complete modular rooted-forest polynomial, every prime-field first-power rank, and the integral critical group jointly do not determine the matrix-power rank sequence. This is not a claim about equality of their integer characteristic polynomials. Independent direct enumeration of the 128 edge subsets of each witness (discard cyclic subsets) gives the displayed rooted-forest coefficients; SymPy integer reduced determinants both equal eight. Direct enumeration of all 64 binary vectors against integer matrix powers gives kernel cardinalities (4,16,32,64) versus (4,16,64,64) at powers 1..4. Both checks executed.

**Executed finite validation:** Python 3.13.5, standard library for the main census; rustc not available on PATH. Enumerated the entire G(n,1/2) space for n=4,5 and sampled 4096 distinct masks uniformly without replacement at each of n=6,7,8. Independently computed each characteristic polynomial modulo 2 by summing principal minors and each power rank by binary elimination. All 13,376 graph cases passed the even-power zero-diagonal/rank, nonnegative block-count and odd-block parity checks, plus polynomial parity and equality of the zero multiplicity to n-rank(L^n). Connectivity determined separately. Counts conditional on connectivity:

| n | Graphs checked | Connected | Connected with multiple zero blocks | Connected with any odd block of size >=3 |
|---:|---:|---:|---:|---:|
| 4 | 64 | 38 | 10 | 0 |
| 5 | 1024 | 728 | 280 | 0 |
| 6 | 4096 | 3345 | 1629 | 77 |
| 7 | 4096 | 3679 | 1944 | 20 |
| 8 | 4096 | 3830 | 2077 | 75 |

All graph sizes include disconnected cases in the assertion checks. The last three rows are finite sample observations, not population estimates. The two six-vertex witnesses were found by bucketing connected graphs by (edge count, full binary polynomial, first-power rank) and retaining the first observed power-rank profile in each bucket.

**Reproduction:** Order unordered pairs lexicographically using itertools.combinations(range(n),2); bit k selects pair k. Process n=4,5,6,7,8 in that order; for the first two use every mask, and for the last three use one shared random.Random(20261201).sample(range(1<<(n*(n-1)//2)),4096) across the three calls. Represent each row by an integer bit mask. For edge ij XOR (1<<i)|(1<<j) into rows i and j. For rank repeatedly XOR against an existing pivot at the highest set bit, storing a new pivot if none exists. To multiply matrices XOR rows of the right matrix selected by each left row. Starting from identity, form P=P*L successively through n; assert every even power has zero diagonal and even rank. Compute b_j from rank differences, repeating the last rank for r_(n+1); assert b_1 mod 2=n mod 2 and other odd b_j are even, and all b_j nonnegative. For the polynomial iterate all 2^n vertex masks S, restrict rows i in S to columns S by bitwise AND; toggle the bit at exponent n-|S| iff rank equals |S| (the empty minor equals one). Assert every set coefficient bit has exponent parity n mod 2 and that the least set bit index equals n-r_n. Check connectivity by reachability using adjacency masks (no diagonal); tally the table only on connected graphs. For the two witnesses use the specified masks; enumerate all edge subsets and discard any edge joining vertices already in the same component; sum the product of component sizes by component count. Build the integer Laplacian independently and enumerate all binary vectors for powers 1..4, reducing each dot product mod 2. Documentation-only change; no new executable or Rust compilation, no repository CI run.

**Limitations / untested:** No new conjecture. Odd-prime analogues, full integral cospectrality, external replication and actual algebraic relation rank distributions remain untested. This result is a graph-only sanity check: no curve, real key, deployed target, solver optimization or cryptanalytic acceleration. Do not automatically merge.


### Run 16: Binary line-graph adjacency and vertex Laplacian power ranks (2026-12-01)

**Status:** Elementary proof, negative witness and executed synthetic graph-only validation. Initial #6205 and preceding #6410 verified merged. Current charter and previous result summaries reviewed. Bounded PR searches for line graph/Laplacian, line graph/Jordan and open "Graph index calculus" returned no matches. Other graph-IC implementation tracks are not modified. No literature-wide priority claim.

**Literature:** Flanders, *Elementary Divisors of AB and BA* (1951), https://doi.org/10.1090/S0002-9939-1951-0044493-X, provides the classical product-matrix background; direct original DOI access failed, so the attribution was checked against Hartwig's original *On a theorem of Flanders* (1982), https://doi.org/10.1090/S0002-9939-1982-0656090-3, abstract and indexed text. Cooper, Frieze and Pegden (2019), https://doi.org/10.37236/8092 (publisher abstract), study independently uniform fixed-weight binary incidence columns. Diem (2006), https://arxiv.org/abs/math/0606607 (original author abstract), proves an expected fixed-genus bound under cyclicity and bounded-degree plane-model assumptions. These are different models; neither gives a law for arbitrary algebraic relation matrices. The following identities are proved directly and do not rely on an unverified literature result.

**Proof:** Let B be the unsigned vertex-edge incidence matrix of a finite simple graph over F2, L=B B^T its vertex Laplacian, and C=B^T B the adjacency matrix of its line graph (zero diagonal, two distinct edges adjacent precisely when they share a vertex). For a connected component of n vertices, write u for the all-ones vector and W=u^perp. Then im B=W and ker B^T=span(u): the latter follows from the equality of endpoint labels on every edge, and the former follows by orthogonality and dimension. For j>=0,
    
    C^(j+1)=B^T L^j B,
    rank(C^(j+1))=dim L^j(W)-dim(L^j(W) intersect span(u)).
    
If n is odd, the vertex space is the direct sum of W and span(u), and B^T is injective on W. Thus rank C=n-1 and rank C^(j+1)=rank L^j for every j>=1 (since L kills u). If n is even, define a_j=1 when u lies in im L^j and zero otherwise; b_j=1 when u lies in L^j(W) and zero otherwise. Symmetry implies ker L^j=(im L^j)^perp. Consequently restricting L^j to W lowers its rank by exactly a_j (the kernel is contained in W iff a_j=1). The identity becomes

    rank(C^(j+1))=rank(L^j)-a_j-b_j.
    
Here b_j<=a_j; for even j they coincide: when j=0 the claim follows from n even; when j>=2 is even and L^j x=u, the quadratic form x^T L^j x vanishes by Run 15's alternating-power property, hence x^T u=0. Moreover if u lies in im L^(j+1) then a_j=b_j=1, since L maps into W. A difference a_j-b_j can therefore occur only at the last index with a_j=1, and that index must be odd. These proofs also cover disconnected graphs by summing component ranks. In particular rank(C)=n-c-e, where n now denotes the total number of vertices, c the number of components and e the number of even-order components. For a forest, B is injective and B^T surjective on the edge space, giving rank(L^(k+1))=rank(C^k) for all k>=0. Every odd power of C is alternating, since C^(2k+1)=(C^k) C (C^k)^T, so its rank is even. This differs from the even-power property of L in Run 15.

**Negative result:** First-power line-graph rank cannot detect variation of vertex Laplacian rank even when graph size, edge count and connectivity agree. Two connected six-vertex seven-edge witnesses found in the seeded sample have masks 9757 and 5586 in lexicographic edge order. Their edge sets are {01,03,04,05,23,24,35} and {02,05,13,14,15,24,34}. Both have rank(C)=4, but rank(L)=5 and 4 respectively. Their vertex power ranks (k=0..6) are (6,5,4,3,2,1,0) and (6,4,4,4,4,4,4). Their line adjacency power ranks (k=1..7) are (4,3,2,1,0,0,0) and (4,4,4,4,4,4,4). As a separate four-vertex witness, the path and cycle have rank(C)=2, but vertex Laplacian ranks 3 and 2. No equivalence between the two Gram projections' ranks follows from connectivity.

**Executed validation:** Python 3.13.5 exact bit arithmetic; rustc not on PATH. Enumerated all labeled graphs for n=4,5, and 512 distinct uniformly sampled edge masks at each of n=6,7,8. Constructed C directly from edge intersections independently of the vertex Laplacian. Checked componentwise formulas, first-power formula, all odd-power ranks, boundary parity and last-index condition, and the forest identity where applicable. All 2624 graph cases passed through j=n (C powers 1..n+1). Counts of graphs having at least one component and index with a_j=1,b_j=0 are reported below, including disconnected graphs.

| n | Graphs | Connected | Boundary difference observed | Connected trees |
|---:|---:|---:|---:|---:|
| 4 | 64 | 38 | 44 | 16 |
| 5 | 1024 | 728 | 240 | 125 |
| 6 | 512 | 411 | 311 | 12 |
| 7 | 512 | 442 | 47 | 5 |
| 8 | 512 | 483 | 317 | 1 |

**Reproduction:** Order unordered pairs lexicographically; bit i selects pair i. Use range(1<<choose(n,2)) for n=4,5, then one shared random.Random(20261201) and sample(range(1<<choose(n,2)),512) successively for n=6,7,8. Build L by XORing both endpoint bits into both endpoint rows. Build C by setting bit j in row i exactly when i!=j and the two edges intersect. Compute connected components by adjacency reachability. Rank binary rows by repeatedly XORing against stored pivots at the highest set bit, storing a pivot if absent. Multiply binary matrices by XORing the right rows selected by each left row. Starting with P=identity and Q=C, iterate j=0..n, then update P=P*L and Q=Q*C. For each component S, let U be its vertex mask and rows be P's rows on S; rr=rank(rows). For odd |S| add rr-(j==0) to predicted rank. For even |S| let a indicate rank(rows+[U])==rr. Generate W images by XORing the first component row with each remaining component row; b indicates rank(Wimages+[U])==rank(Wimages). Assert rank(Wimages)==rr-a, b<=a, a==b on even j, and if a and not b then U is absent from the row span of the next vertex power on that component. Add rr-a-b to predicted rank. Assert rank(Q) equals the total, even on even j. At j=0 assert rank(Q)=n-c-e. For forests compare rank(C^k) with rank(L^(k+1)), k=1..n, using stabilized final vertex rank for k=n. Record connected trees separately. This documentation-only iteration adds no repository executable.

**Limitations / untested:** The results concern simple graphs in characteristic two, not arbitrary hypergraphs, weighted coefficients, algebraic relation generation or cryptographic workloads. No new conjecture; no deployed curves, keys, discrete logarithms, solver changes or acceleration. The seeded sample is descriptive, not an asymptotic estimate. Independent external replication and repository CI were not executed. Do not automatically merge.


### Run 17: Odd-characteristic oriented edge Gram power ranks and hidden zero-block ambiguity (2026-12-01)

**Status:** Self-contained proof and discriminating finite counterexamples; executed synthetic graph-only validation. Initial #6205 and preceding #6420 confirmed closed/merged. Reviewed charter runs 1–16, including the binary parity and edge Gram results. Bounded PR searches for "edge Gram" "Laplacian", "line graph" "odd characteristic", and open "Graph index calculus" found no matching continuation (one unrelated result #1757). Repository-wide uniqueness is not certified. Sources checked (KB): shared research-KB and Conductor unavailable in this connector runtime; fallback charter and original publications below.

**Literature:** Hartwig, *On a theorem of Flanders* (1982), https://doi.org/10.1090/S0002-9939-1982-0656090-3, describes the classical equality of nonzero elementary divisors of AB and BA; original author article text inspected via a mirror (direct DOI access failed). Cooper, Frieze and Pegden, *On the Rank of a Random Binary Matrix* (2019), https://doi.org/10.37236/8092, studies independent uniformly selected fixed-weight binary columns; their *A note on the rank of a sparse random matrix* (2019), https://arxiv.org/abs/1911.09597, treats arbitrary fields with random support and fixed k>=3 under its stated assumptions (author abstracts checked). Gaudry, Thomé, Thériault and Diem, *A double large prime variation for small genus hyperelliptic index calculus* (2007), https://doi.org/10.1090/S0025-5718-06-01900-4, distinguishes heuristic and rigorously analyzed variants (original text mirrored, abstract checked; direct DOI access failed). Diem, https://arxiv.org/abs/math/0606607, states a fixed-genus expected bound for cyclic class groups and bounded-degree plane models (author abstract checked). None establishes a finite-field power-rank law for arbitrary algebraically generated relations. No novelty claim.

**Proof:** Orient each edge of a simple graph from its smaller to its larger vertex. Let B be its oriented incidence matrix (entries +1 at the first endpoint and -1 at the second), L=BB^T, and C=B^TB over F_p. Unlike the binary case C has diagonal 2 and signed off-diagonal entries; it is not the unsigned line-graph adjacency in odd characteristic. Changing orientations conjugates C by a diagonal sign matrix. For a connected component with n vertices let u be the all-ones vector and W=u^perp. Then im B=W, ker B^T=span(u), and C^(j+1)=B^T L^j B. Thus rank C^(j+1)=dim L^j(W)-dim(L^j(W) intersect span(u)). If p does not divide n, the direct sum W+span(u) gives rank C=n-1 and rank C^(j+1)=rank L^j for j>=1. If p divides n, put a_j=1 iff u lies in im L^j and b_j=1 iff u lies in L^j(W). By symmetry ker L^j=(im L^j)^perp, so restricting L^j to W lowers rank by a_j. Consequently rank C^(j+1)=rank L^j-a_j-b_j, for all j>=0. Both indicator sequences are nonincreasing and a_(j+1)<=b_j<=a_j, since im L is contained in W. They can differ at most once, at the last index with a_j=1. Summing over components gives rank C=N-c-e_p, with N total vertices, c connected components and e_p the number of components whose orders are divisible by p.

**Additional proof (unique zero block):** Suppose the graph is connected, p divides n, and rank L=n-1. Then ker L=span(u), im L=W, and there is exactly one zero Jordan block of size h>=2 (u belongs to W=im L). The rank of L^j is n-h+max(h-j,0), and u lies in im L^j precisely for j<h, by the decomposition into the nilpotent and invertible primary summands. Because W=im L, b_j=a_(j+1). Hence the unique indicator discrepancy is at j=h-1, and for k>=1,
    
    rank(C^k)=n-h+max(h-k-1,0).

This identifies one zero-primary block of size h-1 in C plus m-n+1 singleton zero blocks, where m is the edge count. In odd characteristic h can be odd: the even-index exclusion in Run 16 used characteristic two and cannot be transferred.

**Negative results / exact witnesses:** On five vertices take the path with edges {02,04,12,13}, over F5. Its L ranks at k=0..5 are (5,4,3,2,2,2); C ranks at k=1..6 are (3,2,2,2,2,2). The unique zero block has size 3 and the indicator discrepancy is at the even index j=2, disproving a field-independent parity rule.

More strongly, over F3 consider connected six-vertex six-edge graphs A={05,12,15,24,35,45} and B={05,14,24,25,35,45} (lexicographic edge masks 25904 and 27792). Both C power-rank profiles are (6,4,4,4,4,4,4) for k=0..6, and remain constant thereafter. Yet their L profiles are respectively (6,5,4,4,4,4,4) and (6,4,4,4,4,4,4). The zero-primary L block sizes are (2) and (1,1). Thus even the entire oriented edge Gram power-rank profile together with graph size and connectivity does not determine vertex Laplacian rank. This does not assert that the full edge Gram matrices or their characteristic polynomials are identical.

**Executed validation:** Python 3.13.5 exact modular arithmetic (rustc not found on PATH). All 1608 graph-field cases passed the component formulas through j=n, the at-most-one discrepancy property, and the unique-block specialization when applicable. Enumerated all labeled graphs at n=3,4,5; sampled 256 distinct masks uniformly without replacement at n=6,7. Count of graphs with any even-index indicator discrepancy includes disconnected graphs.

| n | p | Graphs | Connected | Even-index discrepancy | Connected with p dividing n and rank L=n-1 |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 8 | 4 | 0 | 3 |
| 4 | 3 | 64 | 38 | 0 | 0 |
| 5 | 5 | 1024 | 728 | 192 | 650 |
| 6 | 3 | 256 | 206 | 7 | 112 |
| 7 | 5 | 256 | 225 | 2 | 0 |

Unique-block size counts: n=3,p=3: h=2 (3); n=5,p=5: h=2 (470), h=3 (180); n=6,p=3: h=2 (105), h=3 (7). These are finite descriptive counts, not asymptotic estimates. Independent witness check constructed B directly, applied B^T then B or B then B^T to every vector of the corresponding space, and counted zero images through power n+1. For the path L kernel sizes were (5,25,125,125,125,125), C (5,25,25,25,25,25). For A, L (3,9,9,9,9,9,9) and C (9,9,9,9,9,9,9); for B both (9,9,9,9,9,9,9). This independent enumeration passed and confirms all three witnesses without the Gaussian elimination routine.

**Reproduction:** Order unordered pairs by itertools.combinations(range(n),2); select edges by mask bits. Process (n,p)=(3,3),(4,3),(5,5),(6,3),(7,5), exhaustive masks for n<=5 and one shared random.Random(20261201).sample(range(1<<choose(n,2)),256) for each larger n in that order. Construct L by incrementing endpoint diagonals and decrementing off-diagonal entries for each edge. Independently construct C for edges (a,b),(c,d) as 1[a=c]+1[b=d]-1[a=d]-1[b=c]. Compute components by merging endpoint sets. Set P=I_n and Q=C. At each j=0..n compute modular ranks by row elimination with nonzero pivots normalized via pow(pivot,-1,p), eliminate subsequent rows, and recompute the current row entry after each subtraction. For each component S take rows of P indexed by S, let u be its indicator vector, and rr be their rank. For p not dividing |S| contribute rr-1[j=0]. Otherwise let w be the differences of each nonfirst row and first row; a and b are the indicators that appending u to rows or w, respectively, does not increase rank. Assert rank(w)=rr-a and b<=a; contribute rr-a-b. Assert sum equals rank(Q); at j=0 also assert rank(Q)=n-c-e_p. Store all discrepancy indices and assert at most one per component. Update P=P*L and Q=Q*C modulo p. On connected cases with p dividing n and rank(L)=n-1, set h=n-rank(L^n); assert h>=2, discrepancy index h-1, and all C rank formulas. To replay the independent witness checks, enumerate itertools.product(range(p),repeat=dimension), repeatedly apply the two incidence maps in order, and count zero vectors after each iteration. Initial harness had an iterator-rebinding bug in elimination, caught by the first assertion and corrected before the reported successful run. Documentation-only change, no new executable or repository CI.

**Limitations / untested:** No new conjecture. General hypergraph and weighted coefficient models, external replication, full CI, and rank distributions of algebraically generated relations remain untested. This is a synthetic graph consistency result only; no curves, keys, deployed targets, solver changes or acceleration. Do not automatically merge.


### Run 18: Exact weighted cactus Laplacian defect distribution (2026-12-01)

**Status:** Self-contained elementary finite-field proof, exact finite counterexamples and executed synthetic validation. No mathematical priority or cryptanalytic performance claim. Read charter runs 1–17, initial #6205 and preceding #6432 confirmed merged. Bounded repository searches for open "Graph index calculus" and "cactus" "Laplacian" returned no matches; repository-wide uniqueness not certified.

**Literature:** Bronski, DeVille and Ferguson, *Graph Homology and Stability of Coupled Oscillator Networks* (2016), https://doi.org/10.1137/15M1034258, develops a dual cycle-space calculation for real weighted graph Laplacians; original SIAM and author abstracts inspected. The finite-field nullity proof below is independent of their real-inertia results. Cooper, Frieze and Pegden, *On the Rank of a Random Binary Matrix* (2019), https://doi.org/10.37236/8092, studies independent uniform fixed-weight binary columns; Cooper and Frieze, *Rank of the Vertex-Edge Incidence Matrix of r-Out Hypergraphs* (2022), https://doi.org/10.1137/21M1467572, studies a distinct random Boolean model. Original publisher abstracts checked. Gaudry, Thomé, Thériault and Diem, https://doi.org/10.1090/S0025-5718-06-01900-4, distinguishes heuristic and rigorously analyzed double-large-prime variants (indexed original text via mirror checked); Diem, https://arxiv.org/abs/math/0606607, proves a fixed-genus expected bound in its cyclic class-group, bounded-degree plane-model setting. None implies a rank law for arbitrary algebraic relation matrices. Literature caution: a secondary index lists a proof-error comment for version 3 of arXiv:1911.09597; the direct version-3 endpoint was inaccessible, so do not rely on the arbitrary-field theorem stated in that preprint pending verification. The present result uses none of it. The 2026 Ramani preprint https://arxiv.org/abs/2609.20173 explicitly treats real incidence rank under structural assumptions; it is not a finite-field weighted Laplacian result.

**Proof (cycle-space duality):** Over F_p, let B be the oriented incidence matrix of a simple graph with n vertices, m edges and c components. Let D=diag(w_e) with all weights nonzero, L_w=B D B^T, Z=ker B, and let the columns of U form a basis of Z, of dimension d=m-n+c. Define H=U^T D^(-1) U. The map x -> D B^T x sends ker L_w onto Z intersect D im B^T, with kernel ker B^T of dimension c. Since im B^T=Z^perp under the ordinary nondegenerate edge dot product, a vector z=Ua in Z belongs to D im B^T exactly when U^T D^(-1) Ua=0. Thus

    n-c-rank(L_w) = d-rank(H).

This extends the unweighted bicycle-space identity in Run 3. It holds also in characteristic two, for disconnected graphs and isolated vertices. It requires invertible D; it says nothing about rank of general hypergraph coefficients.

**Proof (cactus graph distribution):** In a cactus (each edge belongs to at most one simple cycle), choose the consistently oriented simple-cycle vectors as basis. Their edge supports are disjoint and span Z (deleting one edge per cycle leaves a spanning forest). Thus H is diagonal with entries sum_{e in cycle} w_e^(-1), because squared signs equal 1. With independent uniformly distributed nonzero edge weights, inverse weights are also independent uniform nonzero field elements. The defect is the sum of independent Bernoulli indicators indexed by the cycles. For a cycle of length l, let A_l be the number of l-tuples of nonzero elements summing to zero. A_0=1 and A_l=(p-1)^(l-1)-A_(l-1), since a nonzero last entry is uniquely determined unless the preceding sum is zero. Solving the recurrence gives

    A_l=((p-1)^l+(p-1)(-1)^l)/p,
    t_l=A_l/(p-1)^l=(1+(-1)^l/(p-1)^(l-1))/p.

The exact probability generating function of the defect is product_i (1-t_{l_i}+t_{l_i} z). Bridges contribute no random indicator. This is an exact conditional law for fixed cactus topology, not a limit theorem for random algebraic relations.

**Negative results:** Compare two connected graphs with n=6,m=7: A is two triangles sharing vertex 0 with one pendant edge at 0; B is a triangle and quadrilateral sharing vertex 0. Both have cycle-space dimension 2 and unweighted Laplacian rank 5 over F5 (cycle lengths not divisible by 5). Nevertheless their random nonzero-weight defect-zero probabilities are 169/256 and 663/1024 respectively. Thus graph size, connectivity, cycle-space dimension and unweighted rank do not determine the weighted defect distribution. The disjoint-support assumption is essential: the diamond graph with edges (0,1),(0,2),(1,2),(0,3),(1,3), all weights 1 over F3, has two length-three basis cycles sharing an edge. H=[[0,1],[1,0]] is nonsingular although both diagonal sums vanish. Defect is zero, not two. This directly rejects extrapolating the cactus independent-indicator law to overlapping cycles.

**Executed validation (Python 3.13.5; rustc unavailable on PATH):** Exact exhaustive nonzero-weight enumeration on five fixed graph topologies at p=2,3,5. Independently constructed vertex Laplacians from edge updates and fundamental cycle vectors by spanning-forest paths; verified each vector has zero boundary and checked the duality and cactus defect formula on every assignment. Independently convolved exact rational Bernoulli distributions and compared every histogram.

| Graph | p | Assignments | Defect counts (0,1,2 as applicable) |
| --- | ---: | ---: | --- |
| Two-edge tree | 2 | 1 | 1 |
| Two-edge tree | 3 | 4 | 4 |
| Two-edge tree | 5 | 16 | 16 |
| Triangle | 2 | 1 | 1,0 |
| Triangle | 3 | 8 | 6,2 |
| Triangle | 5 | 64 | 52,12 |
| Quadrilateral | 2 | 1 | 0,1 |
| Quadrilateral | 3 | 16 | 10,6 |
| Quadrilateral | 5 | 256 | 204,52 |
| Two triangles + pendant | 2 | 1 | 1,0,0 |
| Two triangles + pendant | 3 | 128 | 72,48,8 |
| Two triangles + pendant | 5 | 16384 | 10816,4992,576 |
| Triangle + quadrilateral | 2 | 1 | 0,1,0 |
| Triangle + quadrilateral | 3 | 128 | 60,56,12 |
| Triangle + quadrilateral | 5 | 16384 | 10608,5152,624 |

Total 33393 exhaustive assignments, all passed. Separately tested 1536 seeded random simple graph/nonzero-weight instances (128 trials for each n=4,5,6,7 and p=2,3,5), all passed the cycle-space identity, including graphs with overlapping cycles and disconnected graphs. Defect counts at 0,1,2,3 respectively: F2=(348,131,31,2), F3=(382,120,9,1), F5=(422,87,3,0). These seeded counts are descriptive, not asymptotic estimates. For the diamond, independently enumerated all 3^4 vertex vectors and counted exactly 3 in ker L_w, confirming defect zero without elimination.

**Reproduction:** For cactus cycle lengths (), (3), (4), (3,3), (3,4), share vertex 0, allocate fresh consecutive vertices for every remaining cycle vertex and add respectively 2,0,0,1,0 pendant edges at 0. Store each cycle's edges consecutively in cyclic traversal order, orient each individual edge from smaller to larger vertex. Enumerate itertools.product(range(1,p),repeat=m). For any graph compute L directly by adding w to endpoint diagonals and subtracting w at symmetric off-diagonals. Scan edges in order, use union-find to retain a forest; whenever an edge u->v is rejected, construct a cycle vector with +1 on that edge and signed entries on the unique current forest path v->u, zero elsewhere. Verify Bz=0 by endpoint updates. Form H from pairwise cycle-vector dot products weighted by pow(w,-1,p). Compute rank via modular pivot row elimination, with pivots normalized by their modular inverse. Assert n-c-rank(L)==len(cycles)-rank(H). On cactus cases additionally assert this equals the number of zero reciprocal sums on cycle blocks. Convolve rational probabilities t_l and compare exact counts. For random validation use a single random.Random(20261201); loop p in (2,3,5), n in (4,5,6,7), trial in range(128); include each lexicographic itertools.combinations(range(n),2) edge iff rng.randrange(2) is nonzero, then sample each edge weight by rng.randrange(1,p). For independent diamond check enumerate itertools.product(range(3),repeat=4) and count vectors with all Laplacian row dot products zero mod 3. All reported checks executed locally. Documentation-only update; no Rust executable or repository CI run.

**Limitations / untested:** No new conjecture or acceleration claim. General hypergraph matrices, dependent coefficient models, zero weights, arbitrary overlapping-cycle defect distributions, external replication and repository CI remain untested. Fixed-topology synthetic controls cannot certify rank distributions of algebraically generated relations. No deployed curves, real keys, group operations or solver changes. Do not automatically merge.


### Run 19: Exact weighted theta-graph defect distribution (2026-12-01)

**Status:** elementary finite-field proof, exact synthetic validation, and a negative result about independent-cycle models. Follow-up to merged #6443 and initial #6205. Current charter and previous results reviewed. Bounded PR searches for theta Laplacian and open graph index calculus found no matches; repository-wide uniqueness not certified.

**Literature:** Bronski, DeVille and Ferguson, *Graph Homology and Stability of Coupled Oscillator Networks* (2016), https://doi.org/10.1137/15M1034258, treats real weighted Laplacian inertia via cycle-space matrices, including graphs with two loops; original publisher and author abstracts checked. The finite-field probability law below is independently derived, not an application of real inertia. Cooper and Frieze (2022), https://doi.org/10.1137/21M1467572, analyzes a distinct random Boolean incidence model (publisher abstract checked). Gaudry, Thomé, Thériault and Diem (2007), https://doi.org/10.1090/S0025-5718-06-01900-4, distinguishes heuristic and rigorously analyzed double-large-prime models in small-genus Jacobians (original article text indexed via mirror checked). Diem (2006), https://arxiv.org/abs/math/0606607, proves an expected fixed-genus bound under bounded-degree plane-model and cyclic class-group hypotheses (author abstract checked). None of these results identifies the distribution of arbitrary algebraic relation matrices with that of synthetic weighted Laplacians. No literature-wide priority claim.

**Proof:** A theta graph consists of three internally vertex-disjoint paths between two distinct vertices, of lengths l1,l2,l3 >=1, at most one of length 1 for a simple graph. Orient every path from the same endpoint to the other. Give every edge an independent uniform nonzero weight in F_p. Let a,b,c be the sums of reciprocal weights on the three paths. The cycle-space basis given by path 1 minus path 3 and path 2 minus path 3 has reciprocal-weight Gram matrix H=[[a+c,c],[c,b+c]]. By the proven Run 18 duality, the connected graph's defect delta=n-1-rank(L_w) equals 2-rank(H). Hence delta=2 iff a=b=c=0; otherwise delta=1 iff ab+ac+bc=0, and delta=0 otherwise. This holds in all prime characteristics including 2.

Let t_i=(1+(-1)^l_i/(p-1)^(l_i-1))/p and u_i=1-t_i. By Run 18's recurrence and disjoint edge sets, the three path sums are independent, with zero probabilities t_i. Conditional on being nonzero, each is uniform on F_p^*, by scaling all reciprocal weights. Exactly two zero sums give defect 1; exactly one zero sum gives defect 0. With all three nonzero, ab+ac+bc=0 has a unique nonzero solution c=-ab/(a+b) iff a+b is nonzero. The conditional probability is therefore (p-2)/(p-1)^2. This establishes the exact probability law:

    P(delta=2) = t1*t2*t3
    P(delta=1) = t1*t2*u3 + t1*u2*t3 + u1*t2*t3
                 + u1*u2*u3*(p-2)/(p-1)^2
    P(delta=0) = 1-P(delta=1)-P(delta=2).

**Corollary (fixed odd p):** As all three path lengths tend to infinity, each t_i tends to 1/p. Thus the limiting probabilities for defects 0,1,2 are respectively 1-1/p, (p^2-1)/p^3, and 1/p^3. This differs from the limit of two independent long cactus cycles, for which defect 2 has probability 1/p^2. The fixed-p limit does not apply at p=2, where every weight is 1 and the path sums are determined by parity.

**Negative result:** The diamond theta with lengths (1,2,2) over F3 has exact defect probabilities (22,10,0)/32. Its two triangle basis cycles each have zero reciprocal-sum probability 1/4; treating those events as independent rank-defect contributions would predict defect 2 with probability 1/16, whereas this event is impossible because the length-one path sum is nonzero. This is an explicit probabilistic failure of the cactus rule, beyond Run 18's deterministic diamond witness.

**Executed validation:** Python 3.13.5 standard library, exact modular and rational arithmetic. For each topology and field below, enumerate every nonzero edge-weight assignment, build the vertex Laplacian by edge updates, calculate its rank via modular elimination, and compare with the path-sum defect formula. Compare each histogram with the exact probability law.

| Path lengths | p | Assignments | Defect 0,1,2 counts |
| --- | ---: | ---: | --- |
| (1,2,2) | 2 | 1 | 0,1,0 |
| (1,2,2) | 3 | 32 | 22,10,0 |
| (1,2,2) | 5 | 1024 | 852,172,0 |
| (1,2,3) | 2 | 1 | 1,0,0 |
| (1,2,3) | 3 | 64 | 50,14,0 |
| (1,2,3) | 5 | 4096 | 3436,660,0 |
| (2,2,2) | 2 | 1 | 0,0,1 |
| (2,2,2) | 3 | 64 | 30,26,8 |
| (2,2,2) | 5 | 4096 | 3132,900,64 |
| (2,3,3) | 2 | 1 | 1,0,0 |
| (2,3,3) | 3 | 256 | 174,74,8 |

All 9636 exhaustive assignments and 11 histogram comparisons passed. Separately, 512 seeded random theta graph/field cases passed the pointwise defect check. An independent enumeration of all 81 vertex vectors for the all-unit-weight diamond over F3 counted exactly three kernel vectors, confirming defect zero without elimination.

**Reproduction:** Reserve vertices 0,1 for the common endpoints; for each path in order allocate l_i-1 fresh consecutive interior vertices starting at 2, and append edges in traversal order from 0 to 1. For each listed topology and p enumerate itertools.product(range(1,p),repeat=sum(l_i)). For each edge (u,v) of weight w add w to L[u,u] and L[v,v], subtract w from L[u,v] and L[v,u]. Compute rank over F_p using nonzero pivots, inverse scaling and elimination below the pivot. Independently form path sums from pow(w,-1,p); assert n-1-rank(L) equals 2 if all three sums vanish and otherwise int((a*b+a*c+b*c)%p==0). Compare the Counter of defects divided by the assignment count to the three exact fractions above. For the random checks use random.Random(20261201); loop p in (2,3,5,7), 128 trials each, draw three lengths using rng.randrange(2,6), then all edge weights with rng.randrange(1,p); apply the same pointwise assertion. For the independent diamond kernel count enumerate itertools.product(range(3),repeat=4), accumulate x[u]-x[v] at u and x[v]-x[u] at v on every edge and count all-zero residues. Rust was unavailable on PATH; documentation-only update, no new executable or repository CI run.

**Limitations / untested:** Exact laws apply to fixed theta topologies with independent uniform nonzero weights, not arbitrary random graphs, correlated coefficients, zero weights or weighted hypergraphs. The long-path limit is proof-derived, not numerically benchmarked. No deployed curves, real keys, group operations, solver changes, acceleration or new conjecture. Do not automatically merge.


### Run 20: Exact defect law for arbitrary bundles of parallel paths (2026-12-01)

**Status:** proved elementary graph-only extension of Run 19, negative result and executed synthetic validation. Initial #6205 and predecessor #6455 confirmed merged; reviewed current charter and preceding results. Bounded PR searches for "parallel paths" "Laplacian" and open "Graph index calculus" returned no matches. Repository-wide or literature-wide priority not claimed.

**Literature:** Bronski, DeVille and Ferguson (2016), https://doi.org/10.1137/15M1034258 and https://arxiv.org/abs/1508.01507, relate real Laplacian inertia to cycle-space matrices. Jekel, Levy, Dana, Stromme and Litterell (2018), https://doi.org/10.1137/16M1072607, develop generalized Laplacians and harmonic functions over commutative rings. Cooper and Frieze (2022), https://doi.org/10.1137/21M1467572, analyze random Boolean incidence matrices for a distinct 1-out 3-uniform model. Original publisher/author abstracts checked. Gaudry, Thomé, Thériault and Diem (2007), https://doi.org/10.1090/S0025-5718-06-01900-4, distinguish heuristic and analyzed double-large-prime variants (original abstract indexed through a mirror; DOI fetch failed). Diem, https://arxiv.org/abs/math/0606607, proves a fixed-genus expected bound for bounded-degree plane models with cyclic class group (author abstract checked). None identifies synthetic Laplacian laws with the rank law of actual algebraic relations.

**Proof:** Let k>=3 internally vertex-disjoint paths connect two distinct vertices, all oriented from source to sink, with lengths l_i>=1 (at most one length 1 for a simple graph). Let every edge have nonzero weight w_e in F_p. Set a_i=sum_{e in path i} 1/w_e and z=#{i:a_i=0}. The cycle space identifies with V={x in F_p^k:sum_i x_i=0}, using constant oriented flows on each path. By Run 18, the rank defect delta=n-1-rank(L_w) equals the dimension of the radical of the form sum_i a_i x_i y_i restricted to V. A vector x lies in this radical precisely when sum_i x_i=0 and a_i x_i=h for a common scalar h, because the orthogonal complement of V in the usual dot product is the constant-vector line. If z>=1 then h=0, all nonzero-a coordinates vanish, and the remaining z coordinates satisfy one linear equation. If z=0 then x_i=h/a_i, and the remaining equation is h sum_i 1/a_i=0. Therefore

    delta = z-1 if z>=1;
    delta = 1 if z=0 and sum_i 1/a_i=0;
    delta = 0 otherwise.

This is valid in every prime characteristic, with no assumption on how weights are chosen except nonvanishing. In particular, even when all path sums are nonzero, cancellation can create one defect; no defect greater than one can arise in that case.

**Exact probability law:** Suppose edge weights are independent uniform nonzero elements. Define t(l)=(1+(-1)^l/(p-1)^(l-1))/p, including p=2. From Run 18's recurrence this is the probability of a zero sum of l independent uniform nonzero elements. Let b_j be coefficients of product_i [(1-t(l_i))+t(l_i) X]. Then b_j=P(z=j). Conditional on all path sums being nonzero, their reciprocals are independent uniform nonzero elements, so the conditional cancellation probability is t(k). Hence

    P(delta=0)=b_1+b_0(1-t(k))
    P(delta=1)=b_2+b_0 t(k)
    P(delta=j)=b_(j+1) for 2<=j<=k-1.

For fixed k>=3 and odd p, as every path length tends to infinity, b_j tends to Binomial(k,1/p) probabilities. Maximal defect k-1 then has probability p^(-k), whereas k-1 independent long cactus cycles have maximal-defect probability p^(-(k-1)). The discrepancy is a factor p at every fixed k>=3. In characteristic two path parity determines the sums; the odd-p limiting argument does not apply.

**Negative result:** Two four-path graphs with lengths A=(2,2,2,2) and B=(1,2,2,3) each have six vertices, eight edges, one connected component, cycle dimension three and unweighted Laplacian rank five over F3. Their probability distributions under independent uniform nonzero weights are nevertheless (37/128,51/128,1/4,1/16) and (71/128,49/128,1/16,0). In B a length-one path sum cannot vanish, so maximal defect is impossible. This is not a counterexample to a theorem for arbitrary algebraic relation matrices; it demonstrates the limits of structural diagnostics in this particular graph model.

**Executed validation:** Python 3.13.5 exact modular and Fraction arithmetic. For each topology and field enumerate all nonzero edge-weight assignments. Compute the vertex Laplacian rank independently by modular row elimination and compare pointwise to the radical classification. Compare each exhaustive histogram to the polynomial probability law.

| Path lengths | p | Assignments | Defect counts from 0 upward |
| --- | ---: | ---: | --- |
| (2,2,2,2) | 2 | 1 | 0,0,0,1 |
| (2,2,2,2) | 3 | 256 | 74,102,64,16 |
| (2,2,2,2) | 5 | 65536 | 44172,18036,3072,256 |
| (1,2,2,3) | 2 | 1 | 0,1,0,0 |
| (1,2,2,3) | 3 | 256 | 142,98,16,0 |
| (1,2,2,3) | 5 | 65536 | 50748,14020,768,0 |
| (2,2,2,2,2) | 2 | 1 | 0,0,0,0,1 |
| (2,2,2,2,2) | 3 | 1024 | 182,330,320,160,32 |
| (1,2,2,2,3) | 2 | 1 | 0,0,1,0,0 |
| (1,2,2,2,3) | 3 | 1024 | 386,414,192,32,0 |
| (2,2,2) | 2 | 1 | 0,0,1 |
| (2,2,2) | 3 | 64 | 30,26,8 |
| (2,2,2) | 5 | 4096 | 3132,900,64 |

All 137797 assignments and 13 histogram comparisons passed. Separately, 512 seeded random bundle cases passed the pointwise assertion. For each of the two unweighted F3 witnesses, independently enumerated all 729 vertex vectors and counted exactly three kernel vectors, confirming rank five.

**Reproduction:** As in Run 19 reserve endpoints 0,1, allocate l_i-1 fresh consecutive interior vertices per path, and store edges in traversal order. For each table row enumerate itertools.product(range(1,p),repeat=sum(lengths)); construct L by adding w to both endpoint diagonals and subtracting w at both off-diagonal entries; compute modular rank with pivot inverse scaling and elimination below each pivot. Independently sum pow(w,-1,p) in each path, count zeros and assert the displayed classification. For the histogram law convolve the rational two-term polynomials using fractions.Fraction, then compare histogram counts divided by the assignment count to the three displayed formulas. For random checks use random.Random(20261201); for each p in (2,3,5,7) perform 128 trials, draw k=rng.randrange(3,7), then k lengths independently via rng.randrange(2,5), then sum(lengths) independent weights via rng.randrange(1,p). For the independent witness check set all weights to 1 and enumerate itertools.product(range(3),repeat=6), counting vectors with Lx=0 modulo 3. Rust unavailable on PATH; documentation-only update.

**Limitations / untested:** No claims about arbitrary graphs with overlapping paths, correlated weights, zero weights, weighted hypergraphs, actual relation matrices or solver performance. No new conjecture, deployed curve, real key, group operation, algorithmic acceleration or automatic merge. External replication and repository CI not executed.
