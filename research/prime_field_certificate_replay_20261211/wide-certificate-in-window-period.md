# Period rediscovery within a read-ahead window

One bounded retry reached **1.555–1.685×** the fresh-window-only reader’s throughput in pooled measurements. The slowest pooled control ran at **0.974×**, with **24,720 B** of input staging.

## Exact replay

The reader can encounter a different period while its most recent rotation reference still belongs to the current refill. It first tries the existing exact and sparse rotation checks. After both fail, a period originally found by a displaced probe permits one replacement probe starting at row 4. The refill counter makes this retry available at most once per refill interval. A failed or unavailable retry follows the usual rotation-miss path and verifies the record through ordinary replay.

The replacement probe proposes a different period and chooses a complete later reference. It verifies that whole reference by exact arithmetic or a hit in the verified row cache, then proves every span of the candidate record by equality to verified bytes or exact arithmetic on up to two differing rows. Only a complete proof publishes the new period and reference and resets both prediction values. The buffer can serve as a reference only while its refill counter agrees. The existing replacement rule for new refills remains available. [Exact seed replay](wide-certificate-verified-window-seed.md) · [Rediscovery at boundaries](wide-certificate-adaptive-period.md)

The new reader compiles as a separate translation unit from the same C source. Building all readers in one translation unit changed GCC's inlining of the ordinary row loop and slowed unique and dense controls. After isolation, the existing readers' compiled `.text` is byte-identical to the version at `936765e` under the benchmark compiler and flags. The isolated reader loads wide coordinates with an unaligned-safe `memcpy` on little-endian hosts and uses the bytewise little-endian decoder elsewhere.

## Matched measurements

Fixtures contain 16 records of 512 rows at 61, 62 or 63 bits. Every four-record group contains two period-97 records and two period-128 records, in one of two orders. For a record of period *s*, the two fixture patterns change rows 0 and *s*, or 0 and *s* + 3. Each reader opens the same warm file and includes table hashing, membership checks, framing and replay in the timing.

The harness pools three runs pinned to one logical CPU, with seeds 133–135 and 15 rotating groups of eight decisions per measurement. It takes paired throughput ratios before pooling field-level medians. The platform used CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C.

Times are microseconds per 16-record fixture. Ranges cover the pooled medians for each workload and field.

| Workload | Fresh-window retry, µs | In-window retry, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| Starts at 97, changes at 0 and period | 38.212–39.945 | 24.433–26.280 | 1.555–1.628× |
| Starts at 97, changes at 0 and period + 3 | 38.266–39.972 | 24.242–24.960 | 1.566–1.602× |
| Starts at 128, changes at 0 and period | 40.603–41.486 | 24.269–24.980 | 1.647–1.685× |
| Starts at 128, changes at 0 and period + 3 | 39.112–41.429 | 24.825–25.694 | 1.609–1.673× |
| Boundary switches | 22.464–24.917 | 22.508–22.970 | 0.980–1.009× |
| Prefix and leading-period changes | 17.578–22.666 | 17.602–23.593 | 0.974–1.025× |
| Other sparse changes | 17.576–20.418 | 17.348–20.304 | 1.002–1.020× |
| Fixed-period repeated and rotated records | 16.987–18.327 | 16.757–17.395 | 1.005–1.025× |
| Unrelated periodic records | 27.756–33.252 | 25.169–28.199 | 1.090–1.174× |
| Three split changes | 25.449–28.441 | 24.753–26.882 | 1.022–1.051× |
| Dense changes | 47.717–48.980 | 47.268–48.906 | 0.993–1.019× |
| Unique rows | 54.470–54.766 | 54.680–55.557 | 0.995–1.004× |

The lowest independent-run median on a switching fixture was 1.503×. Six independent control medians fell below 0.95×, reaching 0.915×. Their medians across runs cleared the threshold.

A separate CPU-2 comparison interleaved three readers on every fixture. It built the fresh-window-only reader from `936765e`, then measured it alongside both current readers with the same `compile_checks` flags and `measure` routine. The new reader delivered **1.605–1.686×** pooled throughput against the earlier build. Across all 135 control cells, the lowest pooled ratio was **0.990×**. Two individual run medians fell to 0.910× and 0.943× on the fixed-period 128 control with changes at rows 0 and 128. The lowest independent switching median was 1.522×.

The read-ahead buffer holds **24,720 B**. The retry adds one 64-bit refill identifier outside that buffer. GCC reports **30,464 B** for the new entry frame and **30,384 B** for the comparison reader. The retry, replacement, seed, and sparse-span frames are 64, 144, 416 and 336 B. Summing those frames with the entry frame bounds that measured native call chain at 31,424 B before return-address and library allowances. The encoded table remains 8,208 B and the traced Python file wrapper uses 789 B.

## Exact checks

The affine oracle and UBSan agree on 38,520 exhaustive triples and on both switch directions after two or four records. Controls include a false replacement hint, a short candidate, invalid first and reference-period rows, split refills, and an invalid final row for each periodic timing fixture. Packed replay regressions and all 53 repository unit tests also passed.

## Reproduction

```sh
taskset -c 3 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
