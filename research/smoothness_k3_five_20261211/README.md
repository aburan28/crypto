# All optimal five-generator dictionaries on K3 fixture 4

[Proof and chart](REPORT.pdf) · [LaTeX](REPORT.tex) · [All winners](records/winners.tsv) · [Independent check](checks.txt) · [Exchange graph](families.txt)

**There are 413 optimal dictionaries at height eight.** Of these, 251 force mixed additions on just 16 of the 1,614 signed exceptional points. The unique maximum is 56. No generator is present in every winner, and no orbit requires mixing for every winner. [pcc:unverified]

The [frontier proof](../smoothness_k3_frontier_20261211/) establishes that five additions are necessary on this surface at this cap. Each is a sum of two old signed factors, charged once up to sign and fixed across smooth rational fibres. The cap applies to additions. The resulting word must attain the original minimum Shioda height using at most four letters. Both signs, repetitions and every minimizing lift are allowed. [pcc:unverified]

A target forces mixing when **no single selected generator**, even repeated, suffices alongside old letters. The last column below counts points where a single generator suffices only if repeated. Those points are excluded from the mixed score. Counts include both signs and count a negation singleton once. [pcc:unverified]

| Forced mixed points | Winning dictionaries | Repetition cases per dictionary |
|---:|---:|---:|
| [16](records/min/lookup-4.tsv) | 251 | 0 |
| 20 | 106 | 0 |
| 24 | 50 | 0 |
| 28 | 3 | 0 |
| 48 | 1 | 4 |
| 52 | 1 | 4 |
| [56](records/max/lookup-4.tsv) | 1 | 4 |

## How to check completeness

The [producer](search.rs) regenerates the entire eligible pool, including additions that fail every orbit alone. Zero and already available factors cannot occur in an optimum because deleting them would give a solution of size four. The [partition](tree.rs) enumerates every unbanned completion of an early cover. These account for 249,939 of the 364,505 dictionaries passing the projection inequalities. The [exact test](exact.rs) checks signed coefficient vectors against residual old-letter balls. [pcc:unverified]

The [independent implementation](check.rs) derives the linear inequalities from the Gram matrix, permits overlapping paths, deduplicates and splits words into pairs using unpacked coordinates. The two projected streams agree byte for byte. The verifier checks every winner, every interaction and repetition orbit, both endpoint tables and the rejection histogram. See [search costs](run.txt) and [signed native replay](arithmetic.txt). [pcc:unverified]

Only 71 generators occur among winners. The [exchange analysis](families.rs) finds a group of 410 winners sharing indices 277 and 1099. Each of the remaining three omits both. All winners are connected if a step may replace up to three entries and must end at another winner. [pcc:unverified]

## Replay

Use recent stable Rust, Bash, awk and GNU coreutils. From the repository root run either replay command. The finite option assumes the signed atoms, complete exceptional minimum labels and the prior five-generator lower bound. The full replay rebuilds the earlier studies from pinned rank traces, checks both projected streams and evaluates primitive sections on the original model. Allow roughly 5 GB free. Set `EXPORT_DIR` to an empty directory to retain outputs. [pcc:unverified]

```sh
cd research/smoothness_k3_five_20261211
bash replay.sh --finite
bash replay.sh
rustc --edition 2021 --test -O families.rs -o /tmp/k3-graph-test
/tmp/k3-graph-test
rustc --edition 2021 -O families.rs -o /tmp/k3-graph
/tmp/k3-graph | cmp families.txt -
```

Run `pdflatex -halt-on-error REPORT.tex` twice for the PDF. [Tracked digests](SHA256SUMS) cover the classification and extremal records. The [projected stream](PROJECTED.sha256) is regenerated as lexicographically sorted tuples of five little-endian unsigned 16-bit indices. [pcc:unverified]

## Inspect the words

- [Generator indices](records/generators.tsv) start at zero in the complete pool ordered by height then lexicographically positive label. [Orbit indices](records/orbits.tsv) start at zero after the header of [ties-4.tsv](../smoothness_k3_dictionary_20261211/records/ties-4.tsv). A dash denotes an empty list. The first-miss count uses that orbit order. [pcc:unverified]
- [Minimum example](records/min/) and [unique maximum](records/max/) each include local generator definitions, ascending X, Y, Z coefficients for X/Z² and Y/Z³, and signed lookup words. Local slots start at 1001. Negation flips their signs and sends original [atom](../smoothness_k3_dictionary_20261211/records/atoms.tsv) i to 273 − i. The tie field belongs to the representative with smaller ordinate. [pcc:unverified]
- The other reachable points keep words from the [uncapped census](../smoothness_k3_uncapped_20261211/). This classification concerns one finite surface and implies no general speedup. The [session log](../../docs/session-logs/2026-12-11.md) records the unavailable research-kb MCP and parent CI. The earlier unrelated root registry mismatch remains outside the native replay. [pcc:unverified]
