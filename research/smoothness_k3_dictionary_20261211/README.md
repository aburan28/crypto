# Minimum pair dictionaries on four elliptic K3 surfaces

[Report](REPORT.pdf) · [LaTeX](REPORT.tex) · [Producer](../smoothness_fp_20261205/native/surface-sections/src/k3/panel/profile/cover/fibres/uncapped/dictionary.rs) · [Independent finite checker](verify.rs) · [Transcript](run.txt) · [Checks](checks.txt)

**Six fixed additions suffice, and six are necessary** across the four surfaces when each word can use at most one added summand. Each added generator is a sum of two original signed factors and costs one per surface up to sign. Repetition is allowed in the pair. The original factors include ±S on fixture 7. The resulting words use at most four factors and attain the least Shioda height at every reachable point in the [uncapped census](../smoothness_k3_uncapped_20261211/). [pcc:unverified]

The last two columns give the smallest possible height cap on individual additions, first at any dictionary size and then at minimum size. Zero denotes the empty dictionary. The linked proofs give all changes in the minimum as the cap varies. [pcc:unverified]

| Fixture | Five-factor points | Orbits | Minimum additions | First feasible cap | Cap at minimum size |
|---|---:|---:|---:|---:|---:|
| [4](records/proof-4.tsv) | 1,614 | 808 | 4 | 8 | 12 |
| [5](records/proof-5.tsv) | 0 | 0 | 0 | 0 | 0 |
| [7](records/proof-7.tsv) | 2 | 1 | 1 | 6 | 6 |
| [8](records/proof-8.tsv) | 116 | 58 | 1 | 6 | 12 |

Expanding a repaired word gives at most five original letters. Each exception needs five, so the remainder after removing the new letter must be a triple. Testing every minimizing label against all signed pairs and triples gives an exact set cover. For the chosen six additions, merging pairs in the published words handles only 270 exceptions. Rewriting the same labels handles 1,694. Changing labels at the same height resolves the final 38. The proof uses all 1,569 minimizing labels on 867 orbits, including two singleton orbits. [pcc:unverified]

The other reachable points keep their original words. Pair sums cannot enlarge the image. The 102,466 nonimages and unresolved directions on fixtures 1, 2, 3 and 6 remain outside the result. With multiple added summands the constructions still work, but the incidence proof no longer establishes optimality. [pcc:unverified]

## Replay

From the repository root, use recent stable Rust, Bash, awk and GNU coreutils. The first command after changing directories checks the finite certificates from the recorded atoms and minimizing labels. The full replay includes that check, recomputes the census from the [pinned rank traces](../smoothness_k3_panel_20261211/) and verifies the specializations and primitive polynomial witnesses. Allow roughly 5 GB free for temporary data. [pcc:unverified]

```sh
cd research/smoothness_k3_dictionary_20261211
bash replay.sh --finite
EXPORT_DIR=/tmp/k3-dictionary bash replay.sh
rustc --edition=2021 -O read.rs -o /tmp/k3-word
/tmp/k3-word 7 1419 2826 1355
/tmp/k3-word 7 1419 2826 2738
bash ../smoothness_k3_uncapped_20261211/fibre.sh /tmp/k3-dictionary/uncapped 7 1419 | awk '$1 == 2826'
```

The reader accepts fixture, parameter, x and y. It serves the exceptions only. The examples return opposite words. The first is generator 1 minus S plus atoms 228 and 78. The last command reads the original fibre. Omit `EXPORT_DIR` to discard exports. Run `pdflatex -halt-on-error REPORT.tex` twice to rebuild the report. [pcc:unverified]

## Inspect a certificate

- [Atoms](records/atoms.tsv) use one-based indices. Negation sends i to 273 − i, with ±1000 reserved for ±S. A label has eight numerators over three followed by the N and S coefficients. [pcc:unverified]
- [Ties](records/ties-4.tsv) store the smaller ordinate in each orbit. Split the last field into blocks of ten base-36 digits and subtract 18 from each digit. [pcc:unverified]
- [Proofs](records/proof-4.tsv) list the cap, minimum (−1 for infeasible), chosen local IDs and zero-based obstruction rows in the ties file, excluding the header. The checker projects the entire pair universe onto those rows and solves the restricted problem by subset dynamic programming. The largest certificate needs only 2,048 states. [pcc:unverified]
- [Generators](records/generators-4.tsv) include all budget variants. The main flag selects the minimum-size solution at its least cap. Read ascending coefficient lists as X/Z² and Y/Z³. [Lookup](records/lookup-4.tsv) gives a signed local generator ID, three original indices and the zero-based tie for the representative. Negate the whole word for the opposite point. [pcc:unverified]
- [Tracked digests](SHA256SUMS) and [export digests](POOLS.sha256) pin the inputs and outputs. The report separates construction, storage, verification and lookup costs. The [session log](../../docs/session-logs/2026-12-11.md) records the clean checks and unavailable research-kb MCP. The unrelated root registry mismatch remains outside this native replay. [pcc:unverified]
