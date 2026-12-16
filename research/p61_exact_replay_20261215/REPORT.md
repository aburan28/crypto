# Exact membership with a single ordered replay

15 December 2026 · [PR #8373](https://github.com/isogeny-labs/crypto/pull/8373) · [Memory](space.csv) · [Expected cost](cost.csv) · [Probe prices](prices.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Two complete integer inventories passed.** Each contained 2,974,096,502 synthetic records, the full proposal count at 42 labels in the P-61 model. Both tests packed and decoded every record, processed the same 176,214 transactions, and replayed all records once to locate 43 planted matches. The second test forced a general sort in all three runs. All 43 first positions changed as expected. [pcc:unverified]

![Two 32-bit suffixes fit in the space previously used by one 64-bit ID. This makes room for the next sorting slice.](runs.png)

[Diagram](runs.svg) · [Reversed transcript](full.txt) · [Permuted transcript](permuted-full.txt) · [Reversed sample](resident.csv) · [Permuted sample](permuted-resident.csv)

| Observation | Reversed input | Permuted input |
|:---|---:|---:|
| Exact index probes | 528,457 | 528,457 |
| Logical bytes in the three main array types | 14,240,594,536 | 14,240,594,536 |
| Process RSS sampled after replay | 14,243,250,176 | 14,243,237,888 |
| Sampled swap bytes | 0 | 0 |

**What this means for P-61.** The proposed finite policy trades repeated scans for more lookups. Under [#8372](../p61_bounded_replay_20261215/REPORT.md)'s equal item prices, the expected count falls from 24.4803 billion to 22.6173 billion. The 95th percentile rises from 23.7301 billion to about 27.0071 billion. A small extra charge for each index probe can reverse the mean comparison. [pcc:unverified]

The two inputs use a known synthetic order and planted transactions. RSS is a whole-process sample with the arrays live, taken after replay. Peak RSS was not measured. The full scale applies to the inventory and replay lengths only. We did not generate group points, run the modeled billions of random queries, verify a target solution or measure a cold comparison with Pollard rho. [pcc:unverified]

## Three sorted runs in one array

For the [finite model in #8370](../p61_seven_table_20261215/REPORT.md), a valid record has a 61-bit key identifying a class up to sign. Reserve the all-ones value $2^{61}-1$ as an invalid sentinel, outside the field. Keep invalid slots during packing and reject them in lookup. A record needs no stored position. Exact membership tells us when to stop drawing. Only then do we regenerate the proposed records to recover positions. [pcc:unverified]

### The shared sorting pool

Split each key at bit 32. For each sorted run of length $m$ write one bit of value 1 per record followed by a 0 after each of the $2^{29}$ possible high buckets, including empty buckets. This costs $m+2^{29}$ bits. The one for zero-based record $i$ is at offset $i$ plus its high bucket. Store a cumulative count of zero bits at the end of each 512-bit block, including the final partial block. Two selections of terminating zeros give a bucket interval, with the start fixed at zero for bucket zero. Binary search the low 32 bits in that interval. [pcc:unverified]

Use $M=2974096502$ and $L=2\lceil M/14\rceil=424,870,930$. All three runs share an array of $4L$ 64-bit words. The temporary unsorted keys for a run start immediately after the preceding packed suffixes. After sorting, read each pair of keys before writing their two suffixes back into one word. No unread key is overwritten. Odd tails use a single suffix. The high vectors and directories are separate. [pcc:unverified]

| Run | Number of IDs | First raw word | Raw end, exclusive |
|---:|---:|---:|---:|
| 1 | 1,699,483,720 | 0 | 1,699,483,720 |
| 2 | 849,741,860 | 849,741,860 | 1,699,483,720 |
| 3 | 424,870,922 | 1,274,612,790 | 1,699,483,712 |

### Why three?

In this layout, after packing $S$ records, at least $S/2$ words are occupied. With a pool of $U$ words, adding another run leaves at most $U+S/2$ records packed. Starting from zero, $k$ runs can hold at most $U(2-2^{1-k})$. Two runs thus require at least 1,982,731,002 words, or 15,861,848,016 bytes for the pool alone. This lower bound is specific to these field widths and the choice to sort one raw run at a time. [pcc:unverified]

The [page-rounded calculation](space.csv) charges the pool, each high array and each directory plus a 64 MiB reserve. The three-run total is 14,307,725,312 bytes. Four runs would reduce this to 13,476,827,136 bytes at the expense of a fourth search on every valid miss. The three-run layout is the smallest number of runs fitting our 13.5 GiB budget. [pcc:unverified]

## Exactly one replay per completed block

The [full-class counting formula](../p61_seven_table_20261215/REPORT.md#counting-possible-table-entries) gives $M$ classes with $b=42$ labels. Use the original uniform sampling of $b$ distinct lifting abscissae and independent signs. Let $r=2305843010027268529$, $s$ be the number of distinct valid keys and $t=b+1$. For the full class set $s\ge b$ because it includes every individual label. With $D=r-2b+1$, $e=M/D$, the [collision estimate](../p61_seven_table_20261215/REPORT.md#paying-for-losses) gives $\mathbb E(M-s)\le M^2/D$. [pcc:unverified]

Charge all $M$ proposals on every build. As in [#8372](../p61_bounded_replay_20261215/REPORT.md#acceptance-without-a-distinct-count), accept an independent uniform index precisely when it holds the first occurrence of its valid exact key. This gives conditional acceptance $s/M$ with mean $\alpha\ge1-e$. It can be decided during the build with a single cached record. It is unaffected by physical sorting. [pcc:unverified]

Draw independently, charging even identities and misses. Keep the first $t$ matches in draw order. Sort the short list by key, scan all $M$ original records in proposal order and fill each matching range the first time its exact key occurs. Restore the draw order. Repeated draws can each contribute one row. Use the actual checked witness and row, which can differ from the original proposal. Choose the dependency from visible information and independent coins only. As in [#8357](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost), the hidden coefficients give a denominator failure probability $1/r$. Start a fresh block on the same table in that event. [pcc:unverified]

### Expected visits and quantiles

Put $\gamma=r/(r-1)$ and $A=tr/(2M)$. Given the table a block takes $tr/(2s)$ draws in expectation. Weighting by $s/(M\alpha)$ cancels $s$. The exact expected count including every retry is

$$\mathbb E W=M/\alpha + \gamma A/\alpha + \gamma M.$$

The terms count builds, draws and replays respectively. One item is a proposal visit, a draw or a regenerated proposal visit. For 42 labels the separate ceilings on the means include retries. [pcc:unverified]

| Phase | Expected visits at most |
|:---|---:|
| Setup, including rejected builds | 2,974,096,506 |
| Online draws, including misses | 16,669,137,921 |
| Of those draws, misses | 16,669,137,878 |
| Online replay | 2,974,096,503 |

The full integer tests supplied a single build and a single replay of length $M$ each. They used 176,214 transactions in place of the modeled random draws. No performance comparison was made at any label count. [pcc:unverified]

Let $F_0(d)=\Pr[\operatorname{Bin}(d,2M/r)\ge t]$. For a budget of $2M+d$ items at least one build and one replay are necessary. A first-attempt, first-block completion is sufficient. By thinning ideal hits independently with probability $s/M$ conditional on setup and requiring the first $t$ to survive,

$$F_0(d)(1-1/r)(1-e)^{t+1}\le\Pr(W\le 2M+d)\le F_0(d).$$

Indeed the acceptance coin supplies one further factor of $s/M$ before averaging. Jensen's inequality gives the lower bound. The [integer verifier](cost.cpp) uses outward rounding at 256 and 512 fractional bits, with small exact binomial controls and adjacent-integer quantile checks. [pcc:unverified]

## What one extra lookup changes

The 42-label exact policy costs fewer expected items than the 47-label, 10.7-billion-draw policy of [#8372](../p61_bounded_replay_20261215/REPORT.md). It makes **many more searches**. Count one run probe whenever one packed index is queried. A prefix lookup in #8372 uses a single merged index. In the three-run implementation here every affine miss searches all three runs. Searches of the short replay list are separate. [pcc:unverified]

### Expected counts including retries

For the exact index, the expected affine queries are $A/\alpha$ since the identity never triggers a lookup. The draw reaching each new position is independent of whether that position was reached. With $\gamma t$ true hits in expectation, at most two probes per hit can be saved by stopping at an earlier run. Thus

$$3A-2\gamma t\le\mathbb E P_{\rm exact}\le3A/\alpha.$$

For #8372 the prefix count is at most the expected draw ceiling. For a lower bound use the first two reached batches. The second must be reached when the first $d$ ideal draws fall short. Each early buffer interruption can reduce draws by at most $d$. The parent report bounds each such probability by $z<2^{-75}$ and gives a lower bound on the ideal shortfall $q_1$. Hence

$$\mathbb E P_{\rm prefix}\ge(1-1/r)d(1+q_1-2z).$$

| Resource | Exact, three runs | Prefix, one merged run |
|:---|---:|---:|
| Expected items, low | 22,617,330,902 | 24,480,306,182 |
| Expected items, high | 22,617,330,928 | 24,480,308,574 |
| Expected probes, low | 50,007,413,606 | 11,166,280,602 |
| Expected probes, high | 50,007,413,763 | 11,166,282,078 |

### A sensitivity check

Add a common price $x$ per probe to the unit item count. The two expected costs cross at the mean item saving divided by the mean excess probe count. The [integer check](prices.rs) brackets that price between **0.047963 and 0.047965**. If a probe costs 1/21 of an item the three-run score is smaller. At 1/20 the merged-prefix score is smaller. Equal probe prices are an assumption. The two layouts search different directory sizes and suffix widths. [pcc:unverified]

Group costs could also dominate. At most six group additions per independently generated proposal suffice under #8370. A real run must price both builds and replays, fresh uniform point generation, sorting and memory traffic. Include exact row reconstruction and verification, the 43 by 42 dependency calculation, its direct check and final target verification. There is no calibrated conversion from any of these item scores to elapsed time. [pcc:unverified]

## What the inventory checks cover

The test corpus consists of synthetic integer IDs. There is no curve implementation or cryptographic input in either executable. The ordered and permuted runs use the same IDs and transaction sequence. The indexed keys occupy the full 61-bit range at the larger scale, with two invalid entries, ties, legal zero, the greatest legal value and keys at each run boundary. [pcc:unverified]

### Inputs and expected answers

Let $S=2^{q+32}-1$ and $\Delta=\lfloor(S-1)/(n-1)\rfloor$. For rank $i$ from zero through $n-4$ the ID is $i\Delta$, except that the last rank of each complete 1,024-element block repeats its predecessor. Rank $n-3$ holds $S-1$ and both final ranks hold $S$. The medium case has 70,003 records and $q=13$. At full scale $n=M$ and $q=29$. [pcc:unverified]

- **Reversed.** The [first test](inventory.rs) visits each sorted slice in reverse. Its monotone check lets it reverse the slice to sort it. The position reference uses division and checks both possible ranks of a repeated ID. [pcc:unverified]
- **Permuted.** The [second test](permuted.rs) reads local input position $i$ from sorted position $65537i\bmod m$ in a run of length $m$. All six lengths are coprime to 65,537. The first two values strictly increase in every slice, ruling out the reversal path. The reference uses a lower bound and modular inversion. At medium scale a direct search checks the returned position for every selected transaction. [pcc:unverified]

Each test decodes every stored one-bit and suffix, compares against the sorted sequence, and checks each directory count. Each of 43 transaction groups begins with the invalid sentinel and 4,096 adjacent absent IDs, then a planted match. One extra match beyond the stop point tests over-reading. The expected stopping index is 176,213 counting from zero. The input forces a first occurrence at the final record of the reversed inventory. All hits, including duplicates, must be correctly restored to transaction order. [pcc:unverified]

### Independent checks

The [small test](small.csv) covers every length-seven inventory and length-four stream over four choices with a quota of two. Across 4,194,304 direct comparisons, 3,525,681 completed and the others exhausted the stream. All consumed lengths and credited positions matched. The [space check](space.rs) covers 23,750 ordered partitions and 1,048,578 page-rounding cases. [pcc:unverified]

The [receipt checker](receipt.rs) checks 172 hits across four saved transcripts. For the reversed data it searches the three virtual slices directly. For the permuted data it enumerates possible wrap counts instead of using the producer's modular inverse. All five negative controls rejected altered positions, probe count or swap data. These checks of the saved evidence use no full-size allocation. They do not certify execution. [pcc:unverified]

## Reproducing the checks

From this directory run **sha256sum -c SHA256SUMS** followed by **./replay.sh**. Install recent Rust, 64-bit g++, GMP development headers, Bash and GNU utilities. The [price comparison](prices.rs) also reads the sibling #8372 deadline CSV. Keep the two directories together when copying the studies. No S3 or network access is needed. The default replay caps each test at 90 seconds and 1 GiB of address space. It runs the small and medium controls, the two arithmetic ledgers, the sensitivity check and the saved-record checks in optimized and checked builds. [pcc:unverified]

### Optional large allocations

The two full inventory tests are separate from default replay. They ran sequentially on Linux 6.18.64, x86-64, with Rust 1.100.1, a 16 GiB cgroup v2 limit, 4 KiB pages and a 14 GiB process address cap. Both require at least 14.5 GiB free at admission and sample headroom during population. Their guards leave 1 GiB at the sample points. Use a dedicated machine with adequate free memory. From a checkout, compile and run one at a time as follows. [pcc:unverified]

```bash
set -e
work=$(mktemp -d)
for unit in inventory permuted; do
  rustc --edition 2021 -D warnings -C overflow-checks=yes -O \
    "$unit.rs" -o "$work/$unit"
  if [ "$unit" = inventory ]; then
    limit=360
    reference=full.txt
  else
    limit=600
    reference=permuted-full.txt
  fi
  python3 ../../tools/isolated_bench.py busy -- \
    prlimit --as=15032385536 timeout "$limit" \
    "$work/$unit" --full-inventory \
    > "$work/$unit.txt" 2> "$work/$unit.csv"
  cmp "$reference" "$work/$unit.txt"
done
```

The original runs used the repository busy lock from revision 19131839. On an idle standalone host, the same **prlimit** invocation can be used without the repository wrapper. Process samples go to standard error and depend on the host. The transcripts on standard output should match exactly. The program checks the structure and first records in memory and does not save a multi-gigabyte index. [pcc:unverified]

### Scope of the result

The full inventory tests use predetermined synthetic integers and 176,214 consumed transactions each. They are correctness and storage checks. The finite cost model assumes billions of independent uniform draws, a different input distribution and real arithmetic. The [asymptotic proposal in #8371](../p61_affine_slots_20261215/REPORT.md) still has its enumeration exception, and the direct table model retains the $7/13$ item exponent of #8370. Neither timing nor an asymptotic improvement follows from these tests. [pcc:unverified]
