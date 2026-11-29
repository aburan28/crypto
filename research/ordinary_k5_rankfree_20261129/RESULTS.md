# Five-term ordinary prime-field functional control

2026-11-29. Public coordinate-input fixture `../primefield_ic_e2e_20261129/toy.json`; frozen plans in [`PROTOCOL.md`](PROTOCOL.md) and [`DISTINCT_PROTOCOL.md`](DISTINCT_PROTOCOL.md). This uses a charged exhaustive stand-in oracle, not Kaarelson's formal counting engine. No `PCC-*` or matched-rho speedup is claimed.

## Original frozen arm: verified, with a repeated query

The curve `y²=x³+6x+9` over `F_101` has prime order 83, trace 19, discriminant 68, `j=63`, and embedding degree 82 relative to order 83: ordinary, nonsingular, and nonexceptional. Neither the producer fixture nor its algorithm contains the target scalar. The signed factor base for the paper's exact `x<ceil(101^(1/5))=3` bound has four points, over `x=0,1`. The producer enumerated all `4^5=1,024` ordered tuples, found 240 generic tuples with nonzero sum, and stored the lexicographically least tuple for each of 18 covered nonzero group points (712 canonical JSON bytes).

| Charged original-arm field | Observed value |
| --- | ---: |
| Cold build, including validation and table | 3.400 ms |
| Cold end-to-end wall / CPU | 3.838 / 3.811 ms |
| Peak RSS | 10,112 KiB |
| Group additions / scalar calls | 2,565 / 11 |
| Public queries / successful rows | 4 / 3 |
| Independent row rank / dependencies | 2 / 1 |
| Recovered scalar, checked by `dG=Q` | 37 |

[`verify.py`](verify.py) independently reconstructed the cyclic group and all generic table entries, replayed every SplitMix64 public query and relation, checked the modular certificate, and returned [`PASS`](VERDICT.json). The first verifier execution failed on its own tuple-shape unpack before relation replay; [`VERIFY_FIRST_FAILURE.txt`](VERIFY_FIRST_FAILURE.txt) retains that error, and the fixed verifier passed against the **unchanged** [`result.json`](result.json) and [`transcript.jsonl`](transcript.jsonl).

The terminal certificate uses zero-based rows 1 and 2 with weights `82,1`. Those rows have the **same** five-term labels and the same result point `(0,98)` but different public `(alpha,beta)` tags. Their difference gives `(A,B)=(27,6)` modulo 83 and `d=-27/6=37`. This is a valid duplicate-query collision, so this arm alone does not test a dependency among distinct higher-arity rows.

## Frozen distinct-point successor arm: verified

The [`DISTINCT_PROTOCOL.md`](DISTINCT_PROTOCOL.md) amendment was committed before either successor source was written. The producer then skipped repeat nonidentity query points before table lookup; the independent [`verify_distinct.py`](verify_distinct.py) reconstructed that filter and the full generic table without importing producer code. The original producer, transcript, and result remained unchanged. The successor producer was run once; its verifier passed without repair on the retained bytes.

| Charged distinct-arm field | Observed value |
| --- | ---: |
| Exhaustive ordered tuple attempts / generic nonzero tuples | 1,024 / 240 |
| Cold build, including validation and table | 3.750 ms |
| Cold end-to-end wall / CPU | 4.712 / 4.531 ms |
| Peak RSS | 10,240 KiB |
| Group additions / scalar calls | 2,924 / 47 |
| Public queries / unique nonidentity points / repeat points skipped | 22 / 19 / 3 |
| Successful rows / independent rank / dependencies | 5 / 4 / 1 |
| Recovered scalar, checked by `dG=Q` | 37 |

All five admitted rows have distinct result points: `(81,75)`, `(0,98)`, `(59,45)`, `(59,56)`, and `(43,40)`. The terminal certificate has weights `[81,1,81,2,1]` on zero-based rows 0–4 and target tags `(A,B)=(62,23)` modulo 83. Their factor-base columns sum to zero, while `d=-62/23=37` modulo 83. [`VERDICT_DISTINCT.json`](VERDICT_DISTINCT.json) independently replayed all 22 queries, the five rows, rank 4, certificate, and target. The verifier enumerated the toy cyclic group to cross-check the target scalar; the producer used only public coordinates. This demonstrates a distinct-row five-term dependency on a nonweak ordinary prime-field toy curve.

**Post-run signed-base diagnostic.** The four columns are `G,-G,H,-H`, with `G=(0,3)` already in the factor base. Quotienting by these *known* negation identities changes the first two row vectors to `(-1,4)` and `(3,2)`. Row 0 minus twice row 1 eliminates `H`: its public tags are `(62,43)` and its known `G` coefficient is `76` modulo 83, giving `d=(76-62)/43=37`. These two rows also have distinct result points. Thus the frozen five-row certificate is valid for its uncompressed signed-column matrix, but this particular toy instance admits an earlier two-row seeded recovery. The diagnostic was computed after seeing the frozen outcome; it is not a separate performance result.

## Cost boundary

The exhaustive all-target table charges `B^5` group-tuple attempts before queries. With `B=Theta(p^(1/5))`, that is `Theta(p)` setup, above rho's `Theta(p^(1/2))` exponent; the measured toy milliseconds are not a cold speed comparison. The paper's `p^(2/5+o(1))` route requires its separate `p^o(1)` decomposition oracle. This control checks only that five-term generic relation rows and public target tags can be replayed and reduced on a nonweak ordinary prime-field group. It does not establish a growing-family relation oracle, practical deployed-curve performance, or a faster complete ECDLP solve.

The exact source, protocol, fixture, transcript, result, and verdict hashes are in [`SHA256SUMS`](SHA256SUMS).
