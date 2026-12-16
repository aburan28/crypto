# Packed point tables for certificate replay

Keeping the immutable table as bytes and decoding it once per batch reduced retained memory by **13.5–14.9×** and preserved **96.3–98.6%** of decoded-table throughput across all four fields. The temporary tuple still incurs an allocation during verification. Direct packed lookup used far less temporary memory and gave lower throughput.

## Layouts and exactness

All modes validate the same little-endian table of 32-bit coordinate pairs, using the all-ones pair for infinity. A record includes a SHA-256 identifier that binds the table bytes and curve parameters, a declared row count, and three 32-bit indices per row. All modes check table membership, identity, framing, each index, and each point-addition equation.

The decoded control retains Python tuples. The direct packed mode unpacks each point as a row needs it. The fused mode reads the coordinate words from a little-endian byte view and evaluates the determinant directly for ordinary rows. It uses the denominator-cleared check for exceptional rows and uses the portable direct mode on big-endian hosts. The staged mode retains the bytes and decodes one temporary tuple for the whole batch. [Guarded addition check](relation-verification.md) · [Shared validation experiment](https://github.com/isogeny-labs/isogeny-labs/pull/135)

The independent affine oracle agreed on 38,520 exhaustive ordered triples over F7, F13, F17, F19, and F23, including infinity, doubling, inverse pairs, and repeated abscissas. It also agreed on the generated timing fixtures and rejection of truncated records, trailing bytes, an incorrect count or table identity, out-of-bounds indices, wrong sums, malformed points, noncanonical coordinates, and mutable input buffers.

## Repeated batches

Each fixture has 513 point slots and 16 certificates of 512 rows. The timed path includes table validation and hashing, decoded table construction where applicable, all framing checks, and decisions on every row. Three seeds per field each ran 15 passes per mode with rotating order. Table entries are the median of the per-seed throughput ratios against the decoded mode, on CPython 3.12.14 and an Intel Xeon Platinum 8573C.

| Field bits | Direct packed | Fused packed | Staged packed | Retained reduction |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 41.1% | 56.1% | 96.3% | 13.5–13.9× |
| 16 | 44.5% | 61.5% | 98.6% | 14.4× |
| 24 | 43.9% | 61.0% | 97.9% | 14.4× |
| 31 | 48.6% | 59.7% | 98.0% | 14.8–14.9× |

The retained metric counts unique Python objects reachable from the validated table using `sys.getsizeof`. It includes the packed backing bytes. Decoded tables retained 58,069–63,753 bytes and packed tables retained 4,286–4,290 bytes. In separate, untimed `tracemalloc` runs with input buffers already allocated, the peak additional allocations were 29,573–39,257 bytes for decoded, 26,837–36,521 for staged, 1,194–1,270 for direct packed, and 1,530–1,606 for fused packed. The staged result is a reduction in retained table memory while idle. When the batch is active it still materializes the temporary table.

```sh
python3 research/prime-field-ecdlp-followups/packed-point-table.py
```
