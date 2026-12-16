# Bounded read-ahead and exact record reuse

A four-frame window with exact reuse of a verified record improved throughput **1.37–1.45×** over the one-record stream on repeated records. It retained **88.2–97.5%** of already-resident batch throughput across 61–63-bit fields and held unique-input throughput within the 5% limit in both runs. It stages **24,720 B**, one quarter of the complete file-backed batch. [One-record streaming control](wide-certificate-streaming.md)

The paired control isolates transport. Read-ahead by itself gave **1.10–1.13×** the one-record throughput and **71.5–74.5%** of resident throughput on repeated records. Both bare read-ahead measurements fell short of the speed targets. Exact equality within the input window supplied the remaining gain. Rotating each record's cycle preserved within-record reuse but removed equality between records. That control retained **72.4–74.9%** of resident throughput and **1.11–1.14×** one-record throughput.

## Exact replay across refills

The window consumes a header and then its body. When there are too few unread bytes for the next portion, it moves the unread tail to the front and fills the available window space. Header checks and row-count bounds happen before any body is used. Rejecting both buffered trailing data and a non-EOF final read preserves the exact stream boundary.

A fully verified body can serve as a reference while its bytes remain in place. A subsequent record independently passes the table identifier and row-count checks. It reuses the row decision only if the row count, refill counter and entire body match. Within a refill interval, the reader only advances its indices, so a recorded reference cannot change. A refill increments the counter before storing any new input. This invalidates the reference even if the next body has the same address. Each record can cause at most two counter increments, one per header and body request, so the 64-bit counter cannot wrap for a 32-bit record count. Every miss uses the exact record replay path.

## Matched measurements

Two pinned runs used the same synthetic fixture sizes, fields, seeds, timing protocol and platform as the one-record streaming report. Every timed file-backed path opened the same unbuffered, warm local file. The resident control started with certificate bytes already in memory. The table gives ranges across field-level pooled medians of paired throughput ratios.

| Workload | Window reuse / one record | Window reuse / resident | Read-ahead only / one record |
| --- | ---: | ---: | ---: |
| Unique | 1.028–1.035× | 77.9–80.8% | 0.993–1.068× |
| Period 97, identical records | 1.372–1.392× | 88.2–90.1% | 1.114–1.125× |
| Period 128, identical records | 1.431–1.445× | 95.9–97.5% | 1.102–1.109× |
| Period 97, rotated records | 1.131–1.135× | 72.4–73.3% | 1.121–1.130× |
| Period 128, rotated records | 1.115–1.135× | 74.5–74.9% | 1.111–1.129× |

The lowest independent-run median for identical records was 1.371× versus one-record streaming and 87.4% versus resident replay. The lowest independent-run unique median was 1.023× versus one-record streaming.

System call tracing on the 16-record fixture confirmed four 24,720 B reads and one EOF probe for both window variants, compared with 18 reads for the one-record stream. GCC reports 30,336 B for the exact-reuse entry frame. Including the larger nested segment/arithmetic path and return-address allowance gives **30,792 B** of conservative native stack, of which **6,072 B** is verifier scratch outside the input buffer. The encoded table is **8,208 B** in every fixture. The Python file wrapper traces 789 B for all native streaming variants. These measurements exclude the OS page cache and external library frames.

UBSan and the affine oracle passed 38,520 exhaustive triples, wide boundary cases, split and truncation cases, and malformed records. Added cases cover uneven record lengths spanning refills, truncation around every four-frame boundary of the fixture, trailing input already in the window, and a false sum occupying a recycled reference offset. The original streaming and segmented packed controls passed, along with 53 repository unit tests.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
