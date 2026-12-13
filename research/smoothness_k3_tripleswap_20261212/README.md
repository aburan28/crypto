# How far must a smaller K3 dictionary move?

[Report and chart](REPORT.pdf) · [Search](search.rs) · [Costs](records/counts.tsv) · [Signed controls](records/signed.txt) · [Replay](replay.sh)

**Every cover of size at most 33 must introduce at least four new classes relative to each of 22 signed witnesses.** A 33-cover therefore shares at most 29 classes with each witness. This restriction applies to the listed witnesses only. The [larger component](../smoothness_k3_closure_20261212/) retains its earlier three-class restriction. The global minimum on fixture 4 remains **28–34**. [pcc:unverified]

## Model and witnesses

The [original table](../smoothness_k3_top_20261212/check.rs) retains 272 signed factors and all 5,504 genuine triple classes through height 14 at no additional cost. No genuine pair additions. A height-16 class costs one up to sign across all fibres. Keep original minimum lift heights, both signs, all ties, and words of up to two letters with repetition. The 2,728 minimizing labels on 39 finite fibres give 2,137 residual orbits of 4,274 signed targets with 386,926 singleton and 356,240 joint supports. Fixed points, infinity, singular fibres and nonimages remain separate. Every one of the 16,288 classes is available, covering all 176 forced choices and both mixed-count cases without filtering. [pcc:unverified]

| Seed IDs | Origin | Reflected IDs |
| --- | --- | --- |
| 0–3 | [Four repaired dictionaries](../smoothness_k3_partition_20261212/) | 11–14 |
| 4–9 | [Six conditional optima](../smoothness_k3_overlap_20261212/) | 15–20 |
| 10 | [Original witness](../smoothness_k3_four_20261212/records/witness) | 21 |

[Reflection](../smoothness_k3_frontier_20261212/reflection.rs) permutes the entire multiset of support rows including joint pairs. The image of a smaller cover would be another cover at the same difference from the corresponding image seed. So eleven searches suffice. [Mirrors](mirrors.rs) checks involution and distinctness. Independently the [polynomial reader](../smoothness_k3_four_20261212/upper.rs) inspects 765,428 candidates per dictionary, verifies all signed targets on their fibres and records private losses for all 748 deletions. [pcc:unverified]

## Complete enumeration

Fix a seed S of size 34. If a cover of size at most 33 uses k classes outside S, pad it to 33 with unused elements of S. This preserves coverage and k. Enumerate every deletion of k+1 seed members for k from zero through three. A row is lost precisely when every old support intersects the deletion. Each deletion loses at least one row. [pcc:unverified]

For a lost row, an outsider x gives an individual hit via a singleton or a joint support with a retained seed member. Two outsiders can also hit jointly. Sort lost rows by the original number of outside supports, taking at most 64 as a necessary test. Represent a hit set by one bit per test row. A full cover must pass this test. [pcc:unverified]

- If individual masks suffice, order the selected outsiders by decreasing mask size. Bound the union by the sum of their sizes, bounding each later size by the current size. A branch stops only when even this sum falls short. The last mask must contain the uncovered bits.
- Otherwise some test row needs an outsider pair. Scan every such edge xy. Remove all hits of x, y and xy. With a third outsider z, each remaining row needs z alone or an edge xz or yz. Rows outside the union of all incident edges at x and y need individual hits. If their count exceeds the largest individual mask, skip this pair. Otherwise take one uncovered row and try its individual hits and every neighbour of either endpoint. Check actual edge masks for the proposed z. This includes triangles with no individual hits.
- If fewer than k outsiders suffice on the test, the run aborts instead of silently skipping possible extensions. Every surviving proposal is checked against the original complete table, stopping on the first missing row. Any success aborts the exclusion and prints the candidate for signed replay.

| New classes | Deletion sets | More than 64 lost | Full checks |
| ---: | ---: | ---: | ---: |
| 0 | 374 | 0 | 0 |
| 1 | 6,171 | 233 | 0 |
| 2 | 65,824 | 17,183 | 0 |
| 3 | 510,136 | 307,810 | 4,206 |

All 4,206 checks failed. Counts are calls, with possible repeats. The search visited 582,505 deletion sets, at most 282 lost rows each. The counters include 137,800,214 individual pair or triple tests, 4,210,883,251 edge visits and 463 final third-class tests after incident bounds. [pcc:unverified]

## Replay and costs

From this directory run `bash replay.sh` for the full chain. Set `EXPORT_DIR` to an empty directory to retain outputs. To reuse the [parent replay](../smoothness_k3_closure_20261212/replay.sh), set `PRIOR_DIR` to its intact export with ancestors. The script checks the parent, reflection, signed inputs, top table and geometry exports, then compares all new records and signed hashes. Requires Bash, GNU coreutils and stable Rust. The full chain also requires the tools listed by its ancestors. [pcc:unverified]

On this shared worker, the signed stage took 16.8 seconds and the overflow-checked search took 250.1 seconds. Replaying the committed source from clean Git blobs with the checked parent export took 225.2 seconds including compilation, controls and record comparison. Four tests exercise all deletion counts, a feasible individual triple, a triangle of pure joint hits and a false positive rejected on row 65. These are local costs excluding the verified parent replay. [pcc:unverified]

With [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7, the sum with separate dictionaries stays **41–47**. Fixtures 1, 2, 3 and 6 remain unresolved. The restriction gives no general smoothness or speed claim. [pcc:unverified]
