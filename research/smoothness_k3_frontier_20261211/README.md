# The K3 dictionary height and size tradeoff

[Four-page proof and chart](REPORT.pdf) · [Source](REPORT.tex) · [All caps](frontier.tsv) · [Independent checker](check.rs) · [Signed lookup](read.rs)

**On fixture 4, five generators suffice at height eight. At height six exactly two dictionaries of nine work, up to order and signs.** Both require two distinct additions on 56 signed targets. The displayed height-eight construction requires them on 48. Its uniqueness is open. [pcc:unverified]

The table gives the least number of fixed additions per surface. Each addition is the sum of two old signed letters and is charged once up to sign. A word may use any combination of at most four letters, including repetitions. The cap applies to each added section. All original height-four letters and the original ±S on fixture 7 remain available. Each point keeps its globally minimum Shioda height. A dash means the entire permitted alphabet fails. [pcc:unverified]

| Height cap | Fixture 4 | Fixture 5 | Fixture 7 | Fixture 8 |
|---|---:|---:|---:|---:|
| Below 6 | — | 0 | — | — |
| 6 to below 8 | [9](records/h6/gens-4.tsv) | 0 | 1 | [2](records/h6/gens-8.tsv) |
| 8 to below 10 | [5](records/h8/gens-4.tsv) | 0 | 1 | 2 |
| 10 to below 12 | [4](../smoothness_k3_unrestricted_20261211/records/gens-4.tsv) | 0 | 1 | 2 |
| 12 or more | 4 | 0 | 1 | [1](../smoothness_k3_unrestricted_20261211/records/gens-8.tsv) |

## Check the lower bounds

- At cap four every nonzero permitted sum already belongs to the old alphabet. The [checker](checks.txt) tries both pairs of a padded word on the first exceptional orbit of fixtures 4, 7 and 8. Each fails, including both tied lifts on fixture 8. Fixture 5 has no exceptions. [pcc:unverified]
- On fixture 4 at cap six, remove each of [nine disjoint groups](records/groups.tsv) separately. Each removal makes its designated orbit unreachable. Every dictionary must therefore meet each group. Six groups are singletons. The others have 7, 10 and 10 members, leaving 700 possibilities at size nine. The independent verifier tries all of them and finds [two winners](records/optima.tsv). See [the first dictionary](records/h6/) and [the second](records/h6b/). [pcc:unverified]
- At cap eight the [search](eight.rs) stops at its first successful five-generator set. The [previous study](../smoothness_k3_unrestricted_20261211/) showed that any four-generator solution needs height ten. Its unrestricted lower bounds and singleton scans give the other entries by monotonicity, together with the [earlier two-generator construction](../smoothness_k3_dictionary_20261211/records/proof-8.tsv) on fixture 8. [pcc:unverified]

The [height-six constructor](six.rs) keeps inclusion-minimal sets of paid generators for each pair sum. [Word reconstruction](words.rs) minimizes the number of distinct paid letters first. The independent verifier checks every mixed case against each singleton subdictionary, including repetitions. [Search counts](run.txt) and [native arithmetic](arithmetic.txt) cover all three tables. Each table handles all 1,732 exceptional points. The [uncapped census](../smoothness_k3_uncapped_20261211/) covers the other reachable points. The 102,466 nonimages and the unresolved directions on fixtures 1, 2, 3 and 6 remain separate. No general smoothness or speed claim follows. [pcc:unverified]

## Reproduce

Use a recent stable Rust toolchain, Bash, awk and GNU coreutils. From the repository root run either replay command. The finite version assumes the pinned atoms and the complete exceptional minimum labels. The full version includes the finite checks, the earlier censuses from [pinned rank traces](../smoothness_k3_panel_20261211/) and native reconstruction of every signed word on the original models. Allow about 5 GB free for temporary records. Set `EXPORT_DIR` to an empty directory to keep them. [pcc:unverified]

```sh
cd research/smoothness_k3_frontier_20261211
bash replay.sh --finite
bash replay.sh
rustc --edition 2021 -O read.rs -o /tmp/frontier
/tmp/frontier --table
/tmp/frontier 6 4 710 2363 2019
/tmp/frontier 8 4 710 1103 920
```

The arguments are cap, fixture ID, parameter, x and y. The first example uses the same added section twice. The second requires distinct additions. The reader serves exceptional points and selects the first height-six optimum when both apply. Run `pdflatex -halt-on-error REPORT.tex` twice to rebuild the report. [pcc:unverified]

## Record conventions

- Orbit indices start at zero after the header of [ties-4.tsv](../smoothness_k3_dictionary_20261211/records/ties-4.tsv). Group and optimum indices start at zero in the lexicographically ordered list of positive height-six pair labels on fixture 4. [pcc:unverified]
- Within each table, ±1001 and higher absolute values refer to local slots in `gens-ID.tsv`. Original [atoms](../smoothness_k3_dictionary_20261211/records/atoms.tsv) are one-based. Negation sends i to 273 − i and flips the sign on the new slots and on ±1000 for ±S. The tie field indexes the minimizing lifts at the smaller ordinate from zero. [pcc:unverified]
- The primitive section files give ascending coefficients of X, Y and Z representing X/Z² and Y/Z³. [Digests](SHA256SUMS) pin the records. The [journal](../../docs/session-logs/2026-12-11.md) records the clean checks and parent CI. The research-kb MCP was unavailable. The unrelated root registry mismatch remains outside this native replay. [pcc:unverified]
