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
