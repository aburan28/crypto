# Bounded streaming of wide certificate records

The streamed verifier stages **6,180 B** of certificate input against **98,880 B** for the file-backed batch verifier, a 16× reduction. It retained **85.5–91.2%** of file-backed batch throughput across nine workload and field combinations. The lowest individual-run field median was 83.7%. Both goals cleared their thresholds of 4× less staging and 75% of file-backed throughput.

## Exact framing and replay

The native reader consumes a blocking descriptor starting at the first record. Just as for packed replay, the Python wrapper computes the table identifier from the immutable encoded table and field parameters. The C verifier checks the entire table for curve membership once, then checks each record identifier and row count before trusting its length. The stream accepts 1–512 rows per record. The packed format also permits longer records.

A 36-byte header and a body of at most 6,144 bytes fit in a single native array. Each successful read into that array advances the destination by the returned byte count. The reader retries interrupted reads and rejects a read error or EOF before the exact byte count. After consuming the declared record count, a one-byte read must return EOF. The reader combines each body with the next header when another record is expected, so it reads ahead at most 36 bytes past the current body.

Byte framing yields the same triples and record boundaries as the packed parser for records within the limit. Packed and streamed replay use the same index checks, exact arithmetic, checked row cache, and full-block and segment comparisons. A period hint can only select a replay strategy. Reuse requires comparison with the verified bytes in the current record. Sequential discovery can use the middle record only once it arrives.

## Matched throughput

The two file-backed paths open the same warm local file with buffering disabled. The batch path reads the entire file into a Python bytes object before native replay. The streaming path reads directly into native scratch. Both timings include opening and closing the file, hashing, membership, and every certificate decision. The already-resident control receives the same bytes prepared outside the timed region.

Each fixture has 16 records of 512 rows and a 513-slot table. Unique uses 8,192 distinct valid tuples. The two repeated workloads use ordinary addition rows with periods 97 and 128. Results pool two independent runs on one pinned core, with seeds 133–135 and 15 rotating passes of eight decisions per seed. Throughput ratios use paired times within each seed. Times are microseconds per complete batch. The platform was CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C.

| Workload | Field bits | Resident, µs | File batch, µs | Stream, µs | Stream / file batch | Stream / resident |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Unique | 61 | 47.207 | 52.361 | 61.027 | 85.5% | 77.3% |
| Unique | 62 | 48.544 | 53.743 | 61.480 | 87.9% | 78.8% |
| Unique | 63 | 46.337 | 54.690 | 60.308 | 90.8% | 78.1% |
| Period 97 | 61 | 14.858 | 20.690 | 22.813 | 90.5% | 65.1% |
| Period 97 | 62 | 15.084 | 20.877 | 23.041 | 90.3% | 65.2% |
| Period 97 | 63 | 14.865 | 20.552 | 23.023 | 89.7% | 64.6% |
| Period 128 | 61 | 16.661 | 22.370 | 24.569 | 90.9% | 67.6% |
| Period 128 | 62 | 16.797 | 22.639 | 24.835 | 91.2% | 67.6% |
| Period 128 | 63 | 16.436 | 22.265 | 24.683 | 90.2% | 66.6% |

With full reads, the stream uses 18 read calls for 16 records, including the first header and final EOF check. Already-resident repeated batches remain about 1.5× faster. A paired spot check of the refactored resident code against the parent build put the unique workload at 0.962–1.037× parent throughput across fields and both repeated workloads at 0.997× or better.

The encoded table is **8,208 B** in both paths and is measured separately from the certificate input. GCC reports an **11,792 B** native streaming frame including the 6,180 B input array. A conservative verifier stack bound is **12,248 B** including the 400 B segment helper, 32 B wide arithmetic allowance, and 24 B for return addresses. That leaves **6,068 B** of native scratch outside input staging. The Python wrapper traced 789 B with streaming, 99,730 B with file-backed batching (including the input bytes), and 681 B for resident input. These figures exclude OS page cache, system and dynamic-library frames, and fixture generation.

## Checks and reproduction

UBSan and the independent affine oracle agreed on 38,520 exhaustive triples, 12,823 wide membership decisions, malformed batch controls, and the field boundary cases. Framing checks add 5,043 decisions across three fields. They cover read caps from one byte to almost a full record, truncation at every byte of a variable-length two-record fixture, full-sized and oversized records, identical repeated identifiers, an incorrect late identifier, bad indices, wrong sums, and trailing bytes or records. The harness also exercises a closed descriptor and rejects a changed final sum in both repeating workloads. The segmented batch regression harness and 53 repository unit tests passed.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --sanitize --checks-only
```
