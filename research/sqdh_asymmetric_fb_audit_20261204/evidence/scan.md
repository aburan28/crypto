# Evidence log — nonexistence of the five cited Lean files

Reproducible checks run 2026-12-04. The note cites five Lean files as
verification artifacts. This log is the raw search evidence for REVIEW.md.

## 1. On-disk checkouts (crypto, cryptanalysis, workspace, crypto-lean)

```
$ find <checkouts> -iname "*<file>*"   # for each of the five names
SparseHashMoments: 0 matches
SingletonReadout: 0 matches
SqDHCycleLabelTransfer: 0 matches
SqDHSecp256k1Ledger: 0 matches
SqDHAsymmetricCost: 0 matches

$ grep -rIl "SqDH" <all *.lean on disk>
SqDH token in any .lean on disk: 0 files
total .lean files on disk: 4480
```

## 2. crypto-lean (shared Lean library, github.com/aburan28/crypto-lean) — all branches

```
$ for b in <all remote heads>: gh api trees/$b?recursive=1 | grep -iE "sqdh|sparsehashmoments|singletonreadout"
no matching file on ANY crypto-lean branch (51 branches scanned)
```

## 3. GitHub code search, scoped to the relevant owners (default branches)

```
SqDHAsymmetricCost : org:isogeny-labs=0  user:aburan28=0
SqDHSecp256k1Ledger : org:isogeny-labs=0  user:aburan28=0
SparseHashMoments : org:isogeny-labs=0  user:aburan28=0
SingletonReadout : org:isogeny-labs=0  user:aburan28=0
SqDHCycleLabelTransfer : org:isogeny-labs=0  user:aburan28=0
```

Caveat: GitHub code search indexes default branches only; the branch-tree
scan in section 2 is live (not index-dependent) and covers every crypto-lean
branch, closing the indexing-lag gap for the shared Lean library.

## 4. Nearest real adjacent artifact

```
CryptoLean/Combinatorics/LargePrimeGraph.lean (298 lines, no sorry/admit):
51:theorem apply_eq_zero_of_singleton_column (A : Matrix ι κ K) {y : ι → K}
62:theorem vecMul_eq_vecMul_peel [DecidableEq ι] (A : Matrix ι κ K) {y : ι → K} (i : ι)
72:theorem vecMul_eq_zero_iff_peel [DecidableEq ι] (A : Matrix ι κ K) (y : ι → K) {i : ι} {c : κ}
88:def triangle : Matrix (Fin 3) (Fin 3) K
90:theorem triangle_det : (triangle : Matrix (Fin 3) (Fin 3) K).det = 2
96:theorem triangle_vecMul_eq_zero (h2 : (2 : K) ≠ 0) {y : Fin 3 → K}
102:theorem triangle_rank (h2 : (2 : K) ≠ 0) :
109:theorem triangle_dependency_char_two (h2 : (2 : K) = 0) :
120:def bridgeEdge : Fin 7 → (Fin 3 ⊕ Fin 3) × (Fin 3 ⊕ Fin 3)
126:def bridgeIncidence : Matrix (Fin 7) (Fin 3 ⊕ Fin 3) K
130:def bridgeCoeff : Fin 7 → K
133:theorem bridge_dependency : bridgeCoeff ᵥ* (bridgeIncidence : Matrix _ _ K) = 0
140:theorem bridgeCoeff_bridge : (bridgeCoeff : Fin 7 → K) 6 = 2
143:theorem bridge_essential (h2 : (2 : K) ≠ 0) {y : Fin 6 → K}
167:theorem exists_perm_support_of_det_ne_zero {n R : Type*} [Fintype n] [DecidableEq n]
177:theorem allOnes_support_matching :
182:theorem allOnes_rank : (!![1, 1; 1, 1] : Matrix (Fin 2) (Fin 2) K).rank = 1
202:def edgeDiff (u v : V) : V → K
206:def sumZero : Submodule K (V → K)
210:theorem mem_sumZero {x : V → K} : x ∈ (sumZero : Submodule K (V → K)) ↔ ∑ v, x v = 0
213:theorem edgeDiff_mem_sumZero (u v : V) : (edgeDiff u v : V → K) ∈ sumZero
216:theorem finrank_sumZero [Nonempty V] :
230:theorem span_edgeDiff_eq_sumZero {G : SimpleGraph V} (hG : G.Connected) :
262:theorem IsTree.linearIndependent_edgeDiff {G : SimpleGraph V} [DecidableRel G.Adj]
```
