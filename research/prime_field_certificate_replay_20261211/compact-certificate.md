# Compact indices for addition certificates

Using 16-bit row indices reduced the shared synthetic certificate from 102,417 to 53,265 bytes, a **48.0% reduction**. Full CPython verification stayed within 2.4% of the wide format at the median field-level ratio. The 20% throughput target missed at all four field sizes.

## Encoding and decisions

The header contains one byte for index width, followed by two little-endian 32-bit counts for point slots and rows. Each point contains two little-endian 32-bit coordinates, with the all-ones pair representing infinity. A row contains three unsigned indices of the specified width. Both widths go through the same parser, canonical point checks, index bounds checks and guarded addition verifier. [Addition verifier](relation-verification.md)

A table with 65,536 slots can use 16-bit indices because the highest index is 65,535. At 65,537 slots the encoder switches to 32 bits and the decoder rejects a narrow header even if its row indices are numerically small. The replay checks both sides of that boundary and verifies that the last point can be used as an operand and result.

For `T` point slots and `R` rows, the narrow format is `9 + 8T + 6R` bytes and the wide format is `9 + 8T + 12R` bytes. The encoding leaves coordinate widths fixed. It saves 6 bytes per row and has the largest proportional effect when many rows share a point table.

## Measurements

Each shared fixture used 513 point slots and 8,192 rows. Three seeds per field each ran 15 validations per width with alternating timing order. A ratio above one favors narrow indices. Peak memory uses Python's allocation tracer in separate runs and excludes the encoded inputs, which were constructed before the tracer started. The benchmarks ran on CPython 3.12.14 on an Intel Xeon Platinum 8573C.

| Field bits | Median wide/narrow time ratio across seeds | Individual seed ratios | Peak traced allocation range |
| ---: | ---: | ---: | ---: |
| 10 | 0.996× | 0.983–1.035× | 26,176–26,432 B |
| 16 | 0.976× | 0.952–0.986× | 33,584–33,728 B |
| 24 | 1.000× | 0.986–1.033× | 33,780–33,784 B |
| 31 | 1.015× | 1.003–1.058× | 35,748–35,916 B |

The timed operation starts at encoded bytes and ends at the verification decision. Timings cover point parsing, membership, indexing and arithmetic for both formats. Native decoding and transport latency remain separate workloads. [Native replay work](https://github.com/isogeny-labs/isogeny-labs/pull/133)

The replay agreed with the affine oracle on 33,392 encoded exhaustive cases, validated all runtime fixtures with both methods, rejected corrupted final rows, and checked truncated inputs, trailing bytes, bad width tags, out-of-range indices and malformed infinity.

```sh
python3 research/prime-field-ecdlp-followups/compact-certificate.py
```
