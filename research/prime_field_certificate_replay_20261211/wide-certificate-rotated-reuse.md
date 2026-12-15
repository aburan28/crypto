# Exact reuse across rotated certificate records

Matching rotations within a read-ahead window improved ordinary 97-row and 128-row rotated records **1.20–1.30×** over full-record reuse and retained **87.6–97.0%** of already-resident replay throughput. The lowest independent-run median on an identical, unrelated, or unique control was **0.972×** the full-record verifier. Input staging remains **24,720 B**. [Full-record control](wide-certificate-read-ahead.md)

## What counts as a verified match

The reader first checks each header, including its row count and table identifier. Existing full-record equality remains the first reuse check. A distinct body can use a rotation of the first verified period of a previous record only while both bodies are in the same refill interval. The remembered period merely selects a candidate length. Both records must contain at least that many rows.

A candidate shift splits the verified period into a suffix and a prefix. The verifier compares both parts in full against the first period of the current record. These two comparisons prove every row in that period matches a previously verified triple under the same immutable table and field. The verifier then compares each later block to the proved current period, using its actual row count for a partial final block. Any differing byte sends the record through normal exact replay. Only successful replay can install a new reference.

The search tries the last observed shift increment first, then scans at most 256 positions and tests at most 32 anchor collisions. An anchor match only selects a comparison. If the rotation probe fails, the reader uses the usual verifier for later distinct records until the next refill. A refill always invalidates the old reference. This leaves full-record reuse available even when rotation checks are skipped.

## Measurements

The harness compares the same 16 framed records of 512 rows on 61–63-bit fields, including table hashing, membership checks, framing and all row decisions. File-backed methods open the same warm unbuffered file. The resident packed baseline starts with all input bytes in memory. The report pools nine seed timings per field and workload over three runs on a pinned core. Each run uses seeds 133–135 and 15 rotating groups of eight decisions. Measurements used CPython 3.12.14, GCC 14.2.0 and an Intel Xeon Platinum 8573C.

The original rotated workloads advance one row per record. The wider-shift control advances 47 rows modulo the period. The identical control repeats the entire encoded record. The unrelated control uses a different cycle of triples in each record. Unique contains 8,192 distinct tuples. The table gives ranges across field-level pooled medians of paired throughput ratios.

| Workload | Rotated reuse / full-record reuse | Rotated reuse / bare read-ahead | Rotated reuse / resident |
| --- | ---: | ---: | ---: |
| Rotated period 97 | 1.204–1.224× | 1.215–1.234× | 87.6–88.8% |
| Rotated period 128 | 1.288–1.300× | 1.303–1.325× | 96.4–97.0% |
| Wider shifts, period 97 | 1.182–1.187× | 1.191–1.197× | 85.2–85.3% |
| Wider shifts, period 128 | 1.265–1.269× | 1.274–1.280× | 93.0–93.8% |
| Identical records | 0.992–0.999× | 1.225–1.302× | 88.0–95.8% |
| Unrelated periodic records | 0.981–0.986× | 0.981–0.989× | 75.4–77.5% |
| Unique rows | 0.985–1.000× | 0.986–0.996× | 77.6–80.1% |

The lowest individual-run median on an original rotated fixture was 1.196× full-record reuse and 86.7% of resident throughput. On the added wider-shift period-97 stress case, individual-run medians went as low as 84.1% of resident. Each window maintains a single verified reference, so a run of mixed or changed records can lose the rotation gain even when later records would have matched.

GCC reports **30,384 B** for the entry frame, 96 B for the rotation comparison helper, and 400 B for the separate segmented-replay path. With the existing 32 B arithmetic allowance and 24 B for return addresses, the larger path bounds native stack at **30,840 B**, of which **6,120 B** is verifier scratch outside the input window. The encoded table remains **8,208 B** and Python traces 789 B for the file wrapper.

The independent affine oracle and UBSan agreed on 38,520 exhaustive triples, wide point and malformed-frame controls, and the segmented replay regressions. The new circular cases cover many candidate anchors with the same left index, shifts beyond the comparison cap, valid changed rows, and wrong sums in the first period and final one-row partial block. Existing recycled-offset cases also ran through the rotated verifier. All 53 repository unit tests passed.

## Reproduction

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
