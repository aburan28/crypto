# Can the finite P-61 table fit in memory?

15 December 2026 · [PR #8372](https://github.com/isogeny-labs/crypto/pull/8372) · [Memory ledger](memory.csv) · [Deadlines](deadline.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Yes for the array model.** The [#8370 study](../p61_seven_table_20261215/REPORT.md) allowed 16 bytes for each of 6,515,057,421 records, or 97.1 GiB before auxiliary storage. A sorted index of 41-bit prefixes, followed by exact replay of the original stream, has a calculated peak of **13.463 GiB** rounded up. The price is additional work. The new mean is 24.4803 billion items against 15.0093 billion with a resident exact table, under the same unit prices. Equal-sized allocations passed [physical readback](residency.csv) on a 16 GiB host. The full-size table has not been built. [pcc:unverified]

![Charged completion at the two deadlines. The first jump crosses 95 percent only with the longer deadline.](jumps.png)

[Vector figure](jumps.svg) · [Arithmetic](ledger.cpp) · [Ordered matches](order.csv) · [Index control](packed.csv) · [Page reuse](pages.csv)

| Draw limit per batch | Mean items, outward bounds | 95th percentile | 99th percentile |
|:---|---:|---:|---:|
| 10.5 billion | 24,521,012,881 to 24,521,015,247 | 40,545,172,263 | 40,545,172,263 |
| 10.7 billion | 24,480,306,182 to 24,480,308,574 | 23,730,114,842 | 40,945,172,263 |

One item means one original proposal, one regenerated proposal or one draw, including misses and surplus draws. The two tested candidate capacities give the same displayed bounds. The slightly longer deadline improves the 95th percentile and worsens the 99th. No optimum over other schedules is asserted. [pcc:unverified]

### Scope of the comparison

This is a finite alternative to enumeration at 61 bits. It leaves the [uniform proof proposal](../p61_affine_slots_20261215/REPORT.md) unchanged. The full-table model of #8370 has item exponent $7/13$ on growing inputs. Replay does not turn that family into a cube-root method. The repository's [earlier small join](https://github.com/isogeny-labs/crypto/blob/362b1b296ac4298c887aab51900c6533203c99c5/research/ksum_fast_ic_20261118/RESULTS.md) already used filters and recomputation. Its timings do not carry over. There is no measured P-61 solution, running time, full evaluator memory or matched rho comparison here. [pcc:unverified]

## Which matches survive replay?

Take the public P-61 fixture of #8370, with $p=2^{61}-1$, supplied odd prime order $r=2305843010027268529$, $b=47$ labels and $M=6515057421$ proposed formal classes. Use the same seed distribution and a fixed order of proposals. Each valid evaluation has an exact unsigned 61-bit key, the abscissa identifying a pair of opposite points. Mark the identity invalid, separately from the numerical value of the key. Write $s$ for the distinct valid key count. Conditional on the table a fresh uniform draw has exact hit probability $2s/r$. [pcc:unverified]

### Acceptance without a distinct count

Select one proposal index uniformly and evaluate that record first. Cache it and evaluate every other record once in the original order, inserting the cached record at its proper position. Charge $M$ visits on every attempt. Accept if the chosen key is valid and no earlier valid record has that **exact** key. There is exactly one winning index per distinct key. An instance with $s=0$ is never accepted. Discard the chosen index after acceptance. [pcc:unverified]

By the collision estimate in [#8370](../p61_seven_table_20261215/REPORT.md#paying-for-losses), with $D=r-2b+1$ and $e=M/D$,

$$\mathbb E[M-s]\le M^2/D,\qquad
\alpha=\mathbb E[s/M]\ge1-e,\qquad
\mathbb E_{\rm acc}[M/s-1]\le e/(1-e).$$

The last inequality follows by weighting the original law by $s/(M\alpha)$ on $s>0$. Expected build visits are $M/\alpha$. The first-occurrence test cannot use short prefixes. Two different exact keys can have the same prefix. [pcc:unverified]

### One batch

Keep the leading 41 bits of every valid record, retaining ties. Count a draw even on the identity. Save each valid draw with a present prefix. End the batch at $d$ draws or $K$ saved candidates, whichever comes first. Regenerate all $M$ original records, including when the candidate list is empty. Resolve exact key equality and use the earliest matching proposal for each draw. A repeated draw can contribute again. Multiple matching records never credit one draw twice. [pcc:unverified]

Keep the first 48 true matches in **draw order**, carrying hits across batches. Discard any later draws of the completing batch, charging them all. The first 48 hits agree with those from an exact dictionary on the same stream. For inventory $[1,2,1]$ and transactions $[2,1,2]$, discovery during replay would list the transaction with key 1 first. It must instead return the initial 2. [pcc:unverified]

Use the checked witness's actual row as in #8370. The visible selection and dependency leave the hidden coefficients independent. A failed denominator starts an independent block on the same table with new draws. The expected block multiplier remains $\gamma=r/(r-1)$. [pcc:unverified]

## How the arrays fit

Use a sorted Elias–Fano representation of unsigned prefixes. A run has $n$ entries of $q+\ell=41$ bits. Store the $\ell$ low bits consecutively. For each of $2^q$ high buckets write one 1 per member, then a 0 even for an empty bucket. This uses $n\ell+n+2^q$ bits. Terminating zeros give bucket boundaries after subtracting preceding zeros. Equal low fields in that bucket are consecutive. [pcc:unverified]

**Build.** Sort blocks of at most $2^{28}$ prefixes in place using eight-byte records. Emit up to $a=25$ runs with $q=28$, $\ell=13$. The raw scratch uses 2 GiB. No run directory is needed for sequential merging. Charge all $M$ positions even if some records are invalid. [pcc:unverified]

**Merge.** Release the raw scratch first. Merge with one head per run, into $q=32$, $\ell=9$. Keep all old and new unary arrays during the merge. For the low fields use 4 KiB pages, $P=32768$ bits each. Free consumed pages before appending each result. After $u$ items the remaining inputs contain at most $13(M-u)$ unread low bits and the output at most $9u$. Each input has at most two partially live pages, and writing the output needs at most two extra pages. Thus the low pool needs at most

$$\left\lceil 13M/P\right\rceil+2a+2\quad\text{pages}.$$

Allocate output pages consecutively in logical order by appending returned page numbers to a vector. After merging, keep only occupied output pages. A 64-bit cumulative zero count per 512 valid unary bits (one for the last short block) suffices for binary search and a local select. The final zero count $2^{32}$ requires more than 32 bits. There can be more items than buckets. [pcc:unverified]

**Online.** A candidate fits in 32 bytes. The key and sign take 62 bits, two residues need at most 62 bits each, an ordinal among at most $2^{27}$ retained candidates takes 27 bits, and a proposal index with an unmatched sentinel takes 33. Sort candidates in place by key and ordinal. Binary search for the first slot of a key during replay. On its first exact match fill the equal range once. Skip later matches by checking the first slot. Sort back by ordinal. [pcc:unverified]

| Array budget in bytes | Build | Merge | Online |
|:---|---:|---:|---:|
| $K=2^{27}$ | 14,455,123,968 | 13,658,894,336 | 13,211,676,672 |
| $K=2^{26}$ | 14,455,123,968 | 13,658,894,336 | 11,064,193,024 |

The [ledger](memory.csv) rounds arrays up to pages and allows an extra page per input unary run. Each phase includes 64 MiB for metadata and small buffers. A free list plus logical page maps need at most eight bytes per physical page, up to 32 MiB at 16 GiB. Use fixed arrays with a shared pool and in-place heapsort. This assumes control of allocation and reuse. Process overhead, the operating system and other workloads remain outside the bounds. [pcc:unverified]

## Counting every batch

For one block, let $T$ be the draw index of hit 48 and $N$ the number of batches actually visited. Couple the exact indicators to independent ideal hits with probability $p_0=2M/r$, retaining each ideal hit with probability $s/M$ conditional on the accepted setup. This coupling is used only for the exact indicators. Let $T_0$ be the draw index of ideal hit 48 and $H$ the ideal hit count through $T$. From the acceptance law and the independence of ideal waiting times from the retention marks,

$$\mathbb E(H-48)\le A=48e/(1-e),\qquad
\Pr(H>48)\le A,\qquad \mathbb E(T-T_0)\le A/p_0.$$

Write $q_j=\Pr[\operatorname{Bin}(jd,p_0)<48]$. For the ideal time the expected number of completed deadlines strictly before it is $\sum_{j\ge1}q_j\le q_1+q_2/(1-q_1)$. Indeed failure after $j+1$ windows requires failure both after the first $j$ windows and in the last independent window. For the actual draw time use [pcc:unverified]

$$\left\lfloor\frac{T-1}{d}\right\rfloor\le
\left\lfloor\frac{T_0-1}{d}\right\rfloor+[H>48]+(T-T_0)/d.$$

### Buffer interruptions

A prefix covers at most $B=2^{20}$ exact keys, whether the records cluster or repeat. The probability of a positive screen is at most $Bp_0$. At the start of each reached batch imagine $d$ fresh draws. Their positive count $X$ is dominated by a binomial of mean $\mu=dBp_0$. Use the 1,024th falling factorial moment. For both capacities and both deadlines the [integer check](ledger.cpp) gives

$$\Pr(X\ge K)\le\frac{\mu^{1024}}{(K-1023)^{1024}}
\le z=(19/20)^{1024}<2^{-75}.$$

Charge each early flush one additional boundary. The other boundaries before $T$ each consume $d$ draws. A batch is reached before its fresh draws are seen, so the expected number of early flushes is at most $z\mathbb E N$. The argument is finite because $N\le T$ and $\mathbb E T<\infty$. Consequently [pcc:unverified]

$$\mathbb E N\le L=
\frac{1+q_1+q_2/(1-q_1)+A(1+1/(dp_0))}{1-z}.$$

Let $W$ count items over all builds and blocks. The ideal first window fails with probability $q_1$, forcing at least two batches in that case. Among the first two reached batches the expected saving in draws due to early flush is at most $2dz$. For the upper bound charge all batches and retries. [pcc:unverified]

$$M+(M+d)(1+q_1)-2dz\le\mathbb E W\le M/(1-e)+\gamma(M+d)L.$$

## Where the quantiles jump

Set $w_j=M+j(M+d)$. For $j=1,2$ the following bounds bracket the discontinuities without assuming that the draw cap always runs to completion. [pcc:unverified]

$$\Pr(W<w_1)\le z,\quad
\Pr(W<w_2)\le 1-q_1+2z,\qquad
\Pr(W\le w_j)\ge 1-e-1/r-q_j-A-jz.$$

Below the first budget there must be an early flush. Below the second there must be an ideal completion by $d$ or an early flush in the first two batches. For the lower bound require the first build to pass, the first 48 ideal hits all to survive, the ideal time to be within $jd$, no early interruptions through completion and no denominator failure. Apply the union bound, conditioning on setup acceptance where appropriate. The quantile is the least integer whose cumulative probability reaches the specified level. [pcc:unverified]

| Deadline in draws | At $w_1$ at least | Strictly below $w_2$ at most | At $w_2$ at least |
|:---|---:|---:|---:|
| 10,500,000,000 | 0.94176332 | 0.94176347 | 0.99999986 |
| 10,700,000,000 | 0.95642223 | 0.95642238 | 0.99999986 |

### What is outside the item price?

With $d=10.7$ billion, the separate expected ceilings are **6,515,057,440** build visits, **11,166,282,078** draws and **6,798,969,058** regenerated records. At most **66,164,802** screen positives are expected, by $\gamma L\mu$. This includes false positives and surplus draws. The item ledger gives each draw the same price. A full run must charge all these additional operations. [pcc:unverified]

- Setup pays for the label draws, sorting, encoding, merge and directory construction. The two kinds of proposal visits together use at most six group additions per record by #8370. Sorting costs $O(M\log M)$ comparisons per build. [pcc:unverified]
- Each draw pays for generation and tests. A prefix lookup uses two directory searches, up to two 512-bit scans and a low-field binary search. With in-place heapsort, a batch of $c$ candidates costs $O(c\log(c+1)+M\log(c+2))$ comparisons to resolve and restore order. [pcc:unverified]
- Charge the 48 selected witnesses per block for reconstruction and direct checks. Include the dependency on the 48 by 47 matrix, verification of the row combination and final check on the original curve as in [#8357](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost). None of these prices has been converted to seconds. [pcc:unverified]

### Independent controls

Run **sha256sum -c SHA256SUMS** and **./replay.sh** with Bash, GNU utilities, recent Rust, 64-bit g++ and GMP development headers. Two builds must match all five CSVs. The [arithmetic](ledger.cpp) encloses binomial probabilities at 256 and 512 fractional bits, reusing the #8370 small exact control. [pcc:unverified]

The [order test](order.rs) covers 1,861,860 small streams and schedules against direct matching. Prefix-only acceptance fails on 130 of 1,252 index choices. [Packed runs](packed.rs) check 3,515,121 lookups including dense and multiblock runs. [Page recycling](pages.rs) checks 425,642 synthetic merges against plain sorting. These are separate controls on integer data. They do not instantiate a complete P-61 pipeline. [pcc:unverified]

## Physical storage on the 16 GiB host

The [Linux allocation check](residency.rs) used the three modeled byte lengths for $K=2^{27}$. It allocated one unsigned-integer array per phase and released each before the next. The program wrote two markers in every logical 4 KiB block, read both back in reverse block order, and checked the sum of the first markers against $n(n+1)/2$ for $n$ blocks. **All three readbacks passed.** [pcc:unverified]

| Pool represented | Logical 4 KiB blocks | Array bytes | Sampled process RSS in bytes |
|:---|---:|---:|---:|
| Build | 3,529,083 | 14,455,123,968 | 14,456,266,752 |
| Merge | 3,334,691 | 13,658,894,336 | 13,660,037,120 |
| Online | 3,225,507 | 13,211,676,672 | 13,212,819,456 |

The [observed samples](residency.csv) come from **/proc/self/smaps_rollup** after readback with each array live. Anonymous memory at each sample exceeded the respective array size. Sampled process swap was zero. The least sampled headroom was 1,680,424,960 bytes, using the smaller of host availability and cgroup allowance remaining. All cgroup memory event counters were zero before and after the run. [pcc:unverified]

These are whole-process samples taken separately. The array starting addresses need only word alignment, so the block counts are logical. This experiment checks whether storage of the proposed size can be allocated and touched here. It cannot establish continuous residency, peak RSS of a real implementation, the throughput of a query or the cost of the actual curve arithmetic. No inventory was generated during this check. [pcc:unverified]

### Reproducing the allocation separately

The host used Linux 6.18.64 on x86-64, Rust 1.100.1, a 16 GiB cgroup v2 limit and 4 KiB base pages. The run used the repository busy lock at revision 31ab134d, a 14 GiB address limit and a 90-second timeout. Only use the optional command below on a dedicated Linux host with sufficient free memory. It checks for at least 1 GiB spare before each allocation and every 64 MiB during population. From this directory in a checkout run

```bash
work=$(mktemp -d)
rustc --edition 2021 -O -D warnings -C overflow-checks=yes \
    residency.rs -o "$work/residency"
python3 ../../tools/isolated_bench.py busy -- \
    prlimit --as=15032385536 timeout 90 \
    "$work/residency" --check-full-allocation
```

The standalone executable reads the ledger at compile time. On an offline Linux host without the repository wrapper, run the same **prlimit** command alone on an idle machine. RSS and free memory will vary. The ordinary offline replay calls [receipt.rs](receipt.rs) to cross-check the recorded sizes, block counts, sums, swap and headroom. It does not repeat this allocation. [pcc:unverified]
