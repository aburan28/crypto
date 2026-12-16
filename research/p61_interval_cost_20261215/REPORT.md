# The finite cost of counting interval decompositions at P-61

15 December 2026 · [PR #8358](https://github.com/isogeny-labs/crypto/pull/8358) · Public test curve `icv1-fp61-tm813574577-a3b71255` · $p=2^{61}-1$, seven summands.

**Finding.** Every valid affine P-61 prefix in [the proposed interval reduction](../p61_interval_m7_20261215/REPORT.md) selects a hardwired table. The literal short branch takes at least $3.77\times10^{30}$ source steps **per count**, including a zero result. These steps are defined by the proof's source language. This finding gives no wall time and places no restriction on other implementations. [pcc:unverified]

![Two different ways to evaluate the count. T is the formal length threshold. The native checks use a field of size 257.](pipeline.png)

[Diagram](pipeline.svg) · [Editable source](pipeline.dot) · [Exact integer ledger](dispatch.csv) · [Prefix results](prefix.csv) · [Manifest](SHA256SUMS)

## Which path runs

The [counting proof](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L146) fixes the arity parameter $j=m-1=6$ and register offset 1400. The [outer validity test](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L115_Top.lean#L34-L47) and [length guard](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Cc.lean#L16-L53) can reject malformed inputs. A well-formed count on an affine point enters the [counting command](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Ora.lean#L21-L33) even if there is no witness. An identity draw is handled outside this command. [pcc:unverified]

Use $\ell$ for the **internal** length, distinct from the total length in the machine theorem. [Reduction](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L70_Red.lean#L13-L14) and [the length definition](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L65_Rate.lean#L29-L31) give the sum of the bit lengths of $p$, two reduced coefficients and two reduced target coordinates, plus the prefix length and one. With $x<421$, each letter has nine bits followed by a sign. Thus $\ell\le5(61)+70+1=376$. The [size coefficient](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L65_Fam.lean#L19), [quadratic term](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Count.lean#L198) and [threshold](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Hr3.lean#L68) give

$$T=\max(18m^2+3m+1,4(1544832m)^4)
=54698721961685319700451426304.$$

The [branch test](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Br.lean#L95-L114) takes the short arm whenever $\ell<T$. The [short program](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Eng.lean#L24-L27) looks up a constant, copies the result, converts it into $w=6T+1$ bits and scans those bits to record the actual output length. The [width](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Eng.lean#L59-L65) is independent of the answer. The asymptotic theorem allows this because $T$ is constant for fixed arity. [pcc:unverified]

## Cost of the literal program

### Cold setup and online execution use different units

[The lookup](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L115_Look.lean#L19-L36) selects one [decision tree](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Tree.lean#L12-L20) of depth $7\ell$, using [seven probe segments](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Look.lean#L26-L40). There is one constant for each pattern in the unshared syntax. The [length selector](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Tree.lean#L40-L48) includes one such tree for every length from 0 through $T-1$. The count of answer leaves before sharing is therefore

$$A=\sum_{i=0}^{T-1}2^{7i}=(2^{7T}-1)/127.$$

Each decision node adds five command constructors and each leaf adds one. With three more constructors per dispatcher level and a terminal skip, the full lookup has $6A-2T+1$ constructor occurrences. The [public generator](../p61_dickson_m7_20261127/p61_audit.rs) alone selects length 303 at the empty prefix, whose unshared tree contains $2^{2121}$ leaves. These are syntactic counts. They do not count distinct answers, reachable bit patterns, physical bytes or operations paid on each path. The fixed-machine theorem treats the description as given. A literal builder would have to account for its construction separately. [pcc:unverified]

### Source-language steps

Under [the command semantics](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Copied/PlibCore.lean#L127-L150), each selector level costs three steps as it tries $T-1,T-2,\ldots,\ell$. One probe costs five and a leaf costs one. The exact source cost of the lookup is

$$L=3(T-\ell)+35\ell+1=3T+32\ell+1.$$

Let $v$ be the count and $H$ its population count in binary. The first six leaves and the target determine the seventh, so $v\le842^6=356346542208545344<2^{59}$. In contrast, the fixed width is $w=328192331770111918202708557825$. Even on a miss, conversion writes $w$ cells and length tagging reads $w$ cells. [pcc:unverified]

In [bit conversion](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L115_Bits.lean#L18-L65), turn $i$ has four steps for sequence nodes, writing and loop bookkeeping, plus two assignments. Each assignment takes at least one and at most $7\lfloor v/2^i\rfloor+18$ steps. Using $\sum_{i=0}^{w-1}\lfloor v/2^i\rfloor=2v-H$, conversion costs between $6w+3$ and $40w+3+28v-14H$. The [length scan](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L113_Out.lean#L57-L70) costs exactly $5w+7+2H$, as each set bit adds two steps. The copy and three sequence nodes add four. Thus the **short branch alone** satisfies [pcc:unverified]

$$L+11w+14+2H\ \le C_{\rm short}\le\
 L+45w+14+28v-12H.$$

The enclosing branch costs three additional steps. Validation, frame construction and the rest of the computation are separate. The upper bound here uses the geometric decay of the value in the halving loop. Using the first value on every turn would overstate this upper bound. [pcc:unverified]

### Compiled selector

In the [literal program compiler](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Copied/PlibCore.lean#L598-L608), the constant assignment for level $k$ becomes a zero operation followed by $k$ increments. It costs [$2k+3$ program steps](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Copied/MachineLemmas.lean#L104-L125). Including the [sequence and branch](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Copied/MachineLemmas.lean#L30-L39), the compiled selector **before the probes** costs

$$\sum_{k=\ell}^{T-1}(2k+5)=(T-\ell)(T+\ell+4).$$

That is at least $2.99\times10^{57}$ program steps per count. These units and the preceding source units describe different levels of the implementation. They must never be added. Neither is a measured cost of the final Turing machine. [pcc:unverified]

## Implication for one cold target

The [parent ledger](../p61_interval_m7_20261215/ledger.csv) bounds the **mean prefix counts** for its weighted rule between 689,028 and 82,190,812. This includes empty counts, the zero-child tests for witness recovery and new blocks on a zero denominator. The bounds depend on the geometric coverage argument. Every counted call satisfies the uniform per-call bounds, so no independence between cost and count is needed. [pcc:unverified]

| Portion charged | Lower bound | Upper bound |
|---|---:|---:|
| Short branch per count, source steps | $3.77\cdot10^{30}$ | $1.50\cdot10^{31}$ |
| Weighted mean, short-branch source steps | $2.60\cdot10^{36}$ | $1.23\cdot10^{39}$ |
| Weighted mean, compiled selector steps | $2.06\cdot10^{63}$ | $2.46\cdot10^{65}$ |

The fixed model's first block separately needs more than $5.11\cdot10^{36}$ expected short-branch source steps. This assumes the specified 203-row stopping rule. Earlier stopping, a different representation of the constants, and alternative exact counters each call for fresh accounting. The bounds provide no finite time for cold setup, linear algebra, final replay or a matched Pollard rho baseline. [pcc:unverified]

## The native reference computes a different cost

The [lookup callback](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/kaarelson_mirror_20261210/lookcnt_exec.rs#L241-L258) computes a dynamic program on demand. Its [counter](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/kaarelson_mirror_20261210/lookcnt_exec.rs#L175-L209) charges one step for the leaf irrespective of its work. Its [tests](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/kaarelson_mirror_20261210/lookcnt_exec.rs#L314-L328) set the toy threshold to the internal length plus 50. The checked-in callback decodes the prefix but calls an unconstrained count. This differs from the behavior described in [iteration 57](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/kaarelson_mirror_20261210/RESULTS.md#L929-L955). The separate [guarded callback](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/kaarelson_mirror_20261210/cccmd_exec.rs#L183-L210) passes the prefix through. [pcc:unverified]

On the published $p=257$, $A=3$, $B=7$, $R=(76,68)$, $m=2$ example, [the Rust control](prefix_check.rs) checks every prefix of length zero through six. The independent reference counts ordered pairs with distinct $x<17$ collinear with $-R=(76,189)$. The target abscissa differs from both allowed inputs. There are two full words with distinct first letters. At length six, two prefixes should return one each and 62 should return zero. The lookup returned two throughout. Across all lengths it disagreed on **123 of 127** cases. The guarded callback agreed on all 127. [pcc:unverified]

| Prefix bits | Cases | Positive reference counts | Lookup errors | Guarded errors |
|---|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 | 0 |
| 1 | 2 | 1 | 1 | 0 |
| 2 | 4 | 1 | 3 | 0 |
| 3 | 8 | 1 | 7 | 0 |
| 4 | 16 | 2 | 16 | 0 |
| 5 | 32 | 2 | 32 | 0 |
| 6 | 64 | 2 | 64 | 0 |

The control supplies the input frame directly and verifies every decoded field and prefix. This isolates the count from [the original frame initializer](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/kaarelson_mirror_20261210/lookcnt_exec.rs#L135-L149), which shifts a 64-bit integer by indices extending beyond 63. The test uses unmodified callbacks and checks overflow. It establishes a discrepancy for the pinned file only. It says nothing about any unarchived revision or a flaw in the Lean theorem. [pcc:unverified]

For a valid count the guarded reference builds [a table of all squares](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/kaarelson_mirror_20261210/cccmd_exec.rs#L96-L106) twice, once in its guard and again in its body. Each table pushes $p$ separate 64-bit values. **One completed table would contain 16 EiB minus 8 bytes of values alone**, excluding keys, capacities and overhead. The two builds need $2p$ pushes in total. The [standalone reference](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/kaarelson_mirror_20261210/engine_count.rs#L81-L96) instead schedules $421p$ candidate tests, with products too wide for its 64-bit arithmetic. These are literal resource requirements if the loops complete. No full-size allocation was attempted. [pcc:unverified]

## Reproduction and decision

Run `./replay.sh` with a C++20 compiler (g++), GMP development headers, rustc, Bash and GNU utilities. It checks the pinned inputs, then compares optimized and checked outputs with both CSVs. The [integer check](dispatch_cost.cpp) expands three small unshared trees, checks 2,080 selector paths and 32,766 width/value cases. It computes all full-size bounds symbolically. The [render script](render.sh) uses Graphviz, Ghostscript, ImageMagick, Pandoc and pdfLaTeX with txfonts. Run `sha256sum -c SHA256SUMS` before regenerating print files, which can carry new metadata. [pcc:unverified]

The literal short program and the two native callbacks cannot substantiate a competitive cold P-61 time. A future finite candidate must charge the count itself, pass the prefix and empty-result controls, and account for its entire cold setup. The asymptotic argument and the open Dickson-root question are unchanged. No solver timing, signed PCC result or leaderboard change is claimed. [pcc:unverified]
