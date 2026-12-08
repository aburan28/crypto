# X6b quad-index packing correction

The old layout allocated six bits per index and decoded with `& 63`.
At n=75, indices through 74 overflow into adjacent fields: `(0,1,2,64)`
decodes as `(0,1,3,0)`. The existing full-point reconstruction check rejected
the resulting incorrect relations, reducing the recorded yield.

The correction reserves the low four sign bits and uses
`w = max(1, bit_length(n-1))` bits per index. The four index offsets are
`4+3w, 4+2w, 4+w, 4`, with mask `2^w-1`. Packed words are internal and are
not persisted by this producer. Enumeration, signed verification, row order,
and full-rank stopping are unchanged.

## Evidence and standing

Historical producer: [crypto@2279bc4f, single_solve_b.py](https://github.com/isogeny-labs/crypto/blob/2279bc4fa8892151fa395d5ac35afe1ef09914be/research/single_solve_20261204/single_solve_b.py).
The attached JSON files are unchanged receipts from the prior local Python
3.12 diagnostic, not independently verified lab results. No historical sweep
JSON or log was overwritten. [pcc:unverified]

| n | Quadruples checked | Legacy failures | Corrected failures |
|---|---:|---:|---:|
| 64 | 635,376 | 0 | 0 |
| 65 | 677,040 | 41,664 | 0 |
| 75 | 1,215,450 | 580,074 | 0 |

`packing_results.json` checks every tuple and covers signs through the
disjoint-field invariant. The accompanying native `../packing_boundary.rs`
independently checks the layout using arithmetic radix expansion and explicitly
enumerates all 16 sign assignments for every tuple. It is a representation
check, not execution of the Python solver.

The native check passed both tests with rustc 1.85.1 on 2026-12-05,
covering 40,445,856 signed tuples. Source syntax, the receipt hashes, and
the new audit note's prose lint also passed. [pcc:unverified]

## Signed-reconstruction diagnostic

The fixed public fixture is y²=x³+103099289x+894837375 over p=1512069187,
r=1511997841, G=(1097470548,604258459), Q=(619985038,1384994137).
There is exactly one ECDLP target Q. The two R queries are specified in
`n75_codec_audit.json`; arity is seven, base policy is the producer's smallest-x
lift, with the original signed 3|4 split and n=75.

| Query | Legacy raw / sorted patterns | Corrected raw / sorted patterns | Legacy rejected reconstructions |
|---|---:|---:|---:|
| 1 | 3,279 / 358 | 5,877 / 389 | 2,598 |
| 2 | 4,860 / 587 | 8,928 / 657 | 4,068 |

Both independent row sets have coefficient rank 75/76 after query 1 and 76/76
after query 2, recovering k=31055538 with kG=Q. Cumulative distinct augmented
rows increase from 711 to 770. Sorted signed-term patterns are not canonical
vectors after cancellation; the JSON records both. [pcc:unverified]

The diagnostic starts a fresh process and constructs the corrected table,
then evaluates both decoders on every collision with separate matrices.
This shared enumeration is a semantics check, not a cold performance comparison
between the codecs. No runtime or space advantage is claimed. The earlier
Python cold IC/BSGS/rho timings are outside this defect PR's scope.

The nested `fixture.n=60` in the archived diagnostic is inherited from the
original fixture metadata. The top-level `n=75` and recorded queries describe
this diagnostic. `followup_protocol.json` also mentions preceding local arms;
only its packing and n75 clauses apply to these receipts. Those archival
fields have been retained rather than silently edited.

## Small native replay

From the parent directory:

```sh
rustc --edition=2021 --test -O packing_boundary.rs -o /tmp/x6b-packing-test
/tmp/x6b-packing-test --nocapture
```

`SHA256SUMS` binds the four unchanged receipts. The production patch was also
checked against the previously exercised widened-codec source; only a comment
and terminal whitespace differ. The full EC diagnostic remains historical
Python evidence; a future native solver replay is separate work.
