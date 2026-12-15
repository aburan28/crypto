# Reusing a validated point table

Validating each shared point table once sped up a batch of 16 certificates with 512 addition rows apiece by **1.62–1.72×** across the four fields. The effect was larger for short certificates and fell to 1.04–1.06× with 8,192 rows per certificate. A single certificate gave a median ratio near one. These are CPython results for validating supplied synthetic relations.

Each table consists of canonical 32-bit coordinate pairs and a distinguished infinity encoding. Validation checks every point and produces an immutable tuple with an identifier derived from the curve parameters and encoded bytes. Each row record provides that identifier, a declared count, and three public table indices per row. Both paths check the identifier, framing, row count, bounds, and every addition identity. The cold path repeats membership validation and computes the table identifier per certificate. The shared path does that work once, inside each timed batch. This interface accepts immutable bytes for the table and rows and assumes the caller supplies a certified prime and the fixed smooth curve. [Addition check](relation-verification.md)

| Field bits | 64 rows per certificate | 512 rows per certificate | 8,192 rows per certificate |
| ---: | ---: | ---: | ---: |
| 10 | 4.758× | 1.617× | 1.046× |
| 16 | 5.238× | 1.699× | 1.041× |
| 24 | 5.189× | 1.716× | 1.064× |
| 31 | 5.048× | 1.681× | 1.063× |

The table gives median ratios across seeds 133–135. Each seed uses 11 paired passes in alternating order per configuration on an Intel Xeon Platinum 8573C running CPython 3.12.14. The single-certificate median ratios range from 0.977 to 1.071 across sizes and fields. Each validated table held 513 points and retained 58,069–63,753 bytes of Python objects by `sys.getsizeof`, with object identities counted once. This estimate excludes the provided buffers and transient allocations. The rows are iterated from their bytes without a decoded row cache.

Both methods agreed with independent affine addition on all 12 generated table fixtures and their rows. The controls rejected different valid table identities, noncanonical coordinates, malformed infinity, mutable buffers, invalid indices, wrong final sums, empty rows, and both single-byte and complete-row truncation.

```sh
python3 research/prime-field-ecdlp-followups/reused-point-table.py
```
