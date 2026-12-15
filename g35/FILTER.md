# An alternative obstruction for fixed inputs and explicit candidates

The [coefficient theorem](BATCH.md) requires reweighting. Here is a separate tradeoff without any changes of weight. It applies to batch-specific filters that select **explicit sets of candidate words**. Include every false candidate in the volume. The final point check may use everything. If the implementation silently skips members of an accepted set, the actual selection rule must satisfy the model for this volume to be a work charge.

Give the filter the entire realized experiment, the first entry of a candidate word, and the joint signatures σ(I) of [the composition model](COMPOSITION.md). The filter can be different at every attempted occurrence and can use arbitrary-degree computations. In addition it can ask for up to floor(a/4) of the other actual slot entries of that candidate, adaptively, where a=ℓ−1. It can accept by any predicate of those replies and the free data. It may use a union of such filters with all channels charged together. It has no separate uncharged input identifying the candidate, such as its position in a traversal. Granting the full word address as a label would vacate the restriction.

Assume all δ_j≤1/100. Either some channel admits r-torsion, or some served position accepts at least

    (N/3)^floor(a/4) = r^(1/4−o(1))

distinct candidate words, or the following lower bounds hold with high probability.

* If a fixed positive fraction of M positions have an accepted true hit passing one of the K shared masks, Δ=Ω(a K^(−1/ceil(a/2))).
* If even one useful verified projection uses only accepted candidates at its active endpoints, Δ=Ω(a/b⁹⁶). Unmasked words are allowed here.

In particular, for the optimized arity, obtaining widespread coverage using total defect o(ℓ) and explicit subpower candidate sets is impossible in this model on the large-order family with small explicit algebra dimension. Exact small pushforwards already fail the one-projection version. Projection uses [the original occurrence rules](../g33/SUPPORT.md).

## Proof

For each i≥2 let B_i contain all entries that differ from a modal label in at least one channel. If fewer than N/3 ordinary entries remain, move that whole slot into B_i. Since all pool sizes are at least 2N/3 eventually, this at most doubles the total size. By [the lemma](COMPOSITION.md) the final total s is ≤16NΔ.

Consider any accepted true word. Each unqueried slot outside its B_i can vary over at least N/3 entries without changing the signatures, the first entry or the adaptive path. All such variations can be simultaneous, even in a noncommutative product. They are candidates, regardless of whether their sums are right or their physical rows are valid. Unless the large-volume alternative holds, fewer than floor(a/4) slots can vary, so at least t=ceil(a/2) entries of this word lie in their B_i.

For fixed sets B_i choose t such slots in at most 2^a ways. The other slots have size ≤N(1+1/ℓ). Counting words as in [the batch proof](BATCH.md), the probability for a uniform residual is bounded by

    C U 2^a (s/(tN))^t,

where U=K for the masked case and U=μ otherwise. For each choice use the geometric mean bound on its t sizes. Because this event depends only on the point and the sets, we need no union over filters, modes or probe paths. Apply (1) of the batch proof with this last probability in the brackets.

For g of order M choose s=c tN K^(−1/t). The log of the probability factor per selected position is at most log C+a log 2+t log c, negative of order a for small enough c. The subset and position counts cost O(aN+g) in total log. For g=floor(N/(2b⁹⁶)) choose s=c tg. The leading negative term in log per position is −t log(N/(cg)), the subset cost is at most ct log(2e aN/(ctg)), and the remaining positive terms are O(a+log b). Taking c small again proves the bound. The successful choices are fully postselected as in the coefficient argument.

## Limits and checks

This statement does not require a classifier to be correct on nonmembers. The large volume is a cost for actually emitting those candidates. A compressed set, an aggregate over a whole accepting class, or an implicit direct choice of a special member using more address information needs separate analysis. The [bounded-piece labels](BATCH.md) with Δ=O(ℓ) identify every word and permit a singleton filter once the answers have been found. This meets the defect scale at optimizing arity but finding the answer still costs work. The [finite script](paths35.py) checks simultaneous changes on adaptive paths and shows what fails if an unrestricted address is disclosed.
