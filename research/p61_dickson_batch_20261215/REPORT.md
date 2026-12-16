# One shared check for four P-61 seven-sums

15 December 2026 · [PR #8390](https://github.com/isogeny-labs/crypto/pull/8390) · [Input plan](PLAN.md) · [Proof rounds](proof.csv) · [Independent check](sums.csv) · [Work](stages.csv) · [Bounds](bounds.csv) · [Replay](replay.sh)

**The full four-case calculation found two matching pairs.** Both matches belong to the planted controls of [#8385](../p61_dickson_coefficients_20261215/REPORT.md). We encoded their positions in 16 bytes and recovered all four coefficient rows, including the two misses. A second implementation recomputed the two final stream evaluations and checked all 61 transitions. [pcc:unverified]

**Sharing the check cuts verifier key visits by 70.4%.** Four separate verifications of the type in [#8389](../p61_dickson_inverse_20261215/REPORT.md#what-fits-in-984-prover-bytes) would read 10,027,427,400 entries. The combined verifier reads 2,967,440,022. The original discovery scan in #8385 already shared the quadruple list. The saving here concerns verification. [pcc:unverified]

![Each bar counts generated keys. The last two bars include all three quadruple passes used in the new proof calculation.](visits.png)

[Chart source](visits.svg) · **Producing the proof is still expensive.** The prover generates 7,674,098,274 keys. Together the two sides generate 10,641,538,296. Those visits exclude index operations, field arithmetic, witness checks and setup. Key visits do not measure elapsed time. [pcc:unverified]

**Evidence boundary.** The challenges here were fixed in advance. This is a repeatable arithmetic test. Interactive soundness requires fresh challenges issued after each message. Replaying the public file alone cannot give that guarantee. [pcc:unverified]

## Which matches are counted?

Use the public fixture $p=2^{61}-1$, $r=2305843010027268529$ and
$$E:\ y^2=x^3-3x+B,\qquad B=\text{0x54aa66b458b77ec}.$$
Trust the supplied prime order $r$. The [Dickson alphabet](../p61_dickson_m7_20261127/PROOF_NOTE.md) gives $b=486$ lifting abscissae. Index positive representatives $a_i$ by increasing abscissa, starting at zero, and choose the smaller ordinate. The second half of the signed list contains their negatives in the same order. [pcc:unverified]

For a batch of $s$ points $Q_e$, take one entry per nondecreasing index tuple, retaining all repetitions. Write $X(S)$ for the abscissa of a point $S\ne O$ and $X(O)=p$ for the 61-bit infinity tag.

| List | Key | Entries |
|:---|:---|---:|
| $U_e$ | $X(Q_e-S)$ for signed triple sum $S$ | $T=\binom{2b+2}{3}=153527724$ |
| $V$ | $X(D)$ for positive quadruple sum $D$ | $C=\binom{b+3}{4}=2353329126$ |

Use $U$ for the concatenation of all $U_e$. A match is an **indexed pair** with the same key. Write $J_e$ for its row count and $J=\sum_e J_e$. Even identical keys keep their separate addresses. An equality says $Q_e=S+D$ or $Q_e=S-D$. No positive quadruple sums to $O$ by the [radius-three census](../p61_dickson_multiplicity_20261215/REPORT.md#one-full-ball-two-computations), so the orientation is unique. [pcc:unverified]

### From pairs to decisions

Any seven signed letters include four with a common orientation. They give at least one indexed pair, with the other three as the signed triple. A pure word repeats the same signed letter seven times. It gives exactly one pair, and there is at most one such word per endpoint since multiplication by seven is invertible. Subtracting the pure indicator therefore detects mixed support. For nonidentity inputs the [mixed-word lemma](../p61_chord_support_20261215/REPORT.md#the-two-word-criterion) gives a legal chord representation, allowing replacement. The identity is a separate raw control. [pcc:unverified]

A signed multiset can have more than one split. The count $J$ alone says how many indexed pairs exist. To tell which rows they belong to we also need the positions of the matches. [pcc:unverified]

## Why one field value suffices

For a fixed triple and quadruple, their two possible endpoints are distinct. Neither is $O$ on this alphabet by the [zero coefficient in #8385](../p61_dickson_coefficients_20261215/panel.csv). Consequently
$$\sum_{Q\ne O}J_Q=2TC=722602529075378448<p.$$
This proves no wrap for **any set of distinct endpoints**. It also gives the exact mean $2TC/(r-1)\le0.313378892637$ per uniform nonidentity endpoint. Reversing the triple gives $J_Q=J_{-Q}$, so taking one representative per opposite pair halves the total. [pcc:unverified]

### Batches with repetitions

There are $q=2b$ signed letters. The radius-three check rules out a nonzero relation of norm at most six. Different triple nets give different points. Each norm-three net has just one multiset. Each unit net has $b$ possibilities after adding an opposite pair. Retain one copy of each net first. For a fixed quadruple there are at most two resulting triple keys matching it, since their translated points must equal $\pm D$. [pcc:unverified]

For extra copies, bound the multiplicity of any quadruple abscissa. Quadruples giving the same oriented point have disjoint supports unless identical. A shared axis would cancel from their difference to give a nonzero relation of norm at most six. Thus at most $b$ support positions are available for each orientation. Across both orientations at most one quadruple is pure, since multiplication by four is invertible and positive representatives never contain opposite points. If $m$ quadruples share the key, $2m-1\le 2b$, hence $m\le b$. [pcc:unverified]

It follows that
$$J_Q\le2C+q(b-1)b=4935768372.$$
This permits up to **467,170,020 rows** with arbitrary repetition in one field sum. The naive $sTC<p$ bound permits only six. One can also deduplicate or break a longer stream into batches. [pcc:unverified]

The [integer check](bounds.rs) includes two failure cases. Five equalities vanish modulo five. Two copies of the same valid address can also pass a total and local equality check while omitting a different match. The verifier needs an integer range bound and distinct positions. [pcc:unverified]

## A complete list in 16 bytes

Order each multiset lexicographically by its nondecreasing index string. Send four unary row counts using a 1 for each match and a 0 after each row. Then send the strictly increasing match addresses within each row in row order. The address of a triple and quadruple is
$$\operatorname{rank}(\mathrm{triple})\,C+\operatorname{rank}(\mathrm{quad}).$$
It fits 59 bits. Pack the least significant bit first into each byte. Require the length dictated by the counts, valid ranges and zero unused bits. Given the public total, strict order and the verified equality of each indexed pair, no unlisted match can remain. [pcc:unverified]

| Original control | Pairs | Signed multisets | Ordered | Mixed |
|:---|---:|---:|---:|---:|
| Identity | 0 | 0 | 0 | 0 |
| First lift at or above 20261215 | 0 | 0 | 0 | 0 |
| Seven distinct axes | 1 | 1 | 5,040 | 5,040 |
| Seven equal letters | 1 | 1 | 1 | 0 |

The 124 bits use 16 bytes after padding. The [address check](addresses.rs) takes the two known planted forms from #8385. For the third row the negative triple uses axes 2, 3, 5 and the positive quadruple uses 0, 1, 4, 6. The last row uses axis 0 throughout. The calculation of $J$ uses neither proposed address. On the smaller control the program obtains the positions by an independent exhaustive comparison. [pcc:unverified]

After unpacking, check each signed sum. Sort each word while preserving repeated letters. Discard duplicate multisets and apply the inherited multiplicity and weight rule once per distinct multiset. Both [full](panel-packed.csv) and [small](tiny-packed.csv) encodings reproduce every column of the original two panels. A duplicate, an out-of-range address and nonzero padding are each rejected. The general cost of finding the list still belongs to the prover. [pcc:unverified]

For decisions alone send a mixed witness for each claimed mixed hit. For all remaining rows jointly prove that the total equals the number of pure indicators, checked directly on the alphabet. Each row already contributes its indicator, so equality leaves no mixed pair. This alternative would use 2,813,912,298 verifier keys on these four rows plus local checks. The full replay uses the complete list method. [pcc:unverified]

## One sumcheck for all rows

Let $u_i$ be bit $i$ of a key $u$, least significant first. Write $\ell_0(X)=1-X$, $\ell_1(X)=X$. For a multiset of keys define
$$H_U(x)=\sum_{u\in U}\prod_{i=0}^{60}\ell_{u_i}(x_i).$$
At a Boolean input this is its frequency. Therefore the sum of $H_U H_V$ on the Boolean cube is exactly $J$ in the field. Pooling is linear in the left histogram. We use the streaming inner-product protocol of [Cormode, Thaler and Yi, §§3.1–3.2 and Appendix B.1](https://arxiv.org/pdf/1109.6882#page=5), as in [#8389](../p61_dickson_inverse_20261215/REPORT.md#what-fits-in-984-prover-bytes). [pcc:unverified]

At round $i$, substitute previous challenges, leave $x_i=X$, then sum over the unused Boolean suffix. The resulting quadratic $g$ must satisfy $g(0)+g(1)=s_i$ for the running claim $s_i$. Send its constant $a$ and quadratic coefficient $c$. The verifier reconstructs
$$g(X)=a+(s_i-2a-c)X+cX^2.$$
Only then reveal a fresh uniform challenge $r_i$ and take $s_{i+1}=g(r_i)$. Finally check $s_{61}=H_U(r)H_V(r)$ by independent stream evaluation. The verifier can sample privately before scanning, retaining secrecy until each reveal. [pcc:unverified]

If a running claim is false the difference from the honest quadratic is nonzero. By the root bound the chance a fresh challenge hides the error is at most $2/p$ at each step. With the positions fixed before the proof, the interactive error is at most $122/p$. This is an application of [Boolean sumcheck](https://lance.fortnow.com/papers/files/mip2.pdf#page=8). It does not apply to the fixed transcript. [pcc:unverified]

### Payload for this panel

The address list implies $s_0=J$, leaving 122 prover field words. With eight bytes per word, the prover sends **992 bytes** including the 16-byte list and the verifier sends **488 bytes** of challenges. These are protocol payloads, excluding framing, fixture data and transport. The [CSV](proof.csv) records redundant values for audit. The count-only version sends $J$ explicitly and needs 984 prover bytes, losing the row assignments. [pcc:unverified]

## Generating the messages in blocks

A Boolean suffix contributes only when the two keys agree there. This observation underlies the sparse prover in [Cormode, Thaler and Yi, Appendix B.1](https://arxiv.org/pdf/1109.6882#page=11). We exploit the same property while retaining only a small tensor for a whole block of upcoming rounds. [pcc:unverified]

Suppose $j$ low bits are fixed. Put $w_j(u)=\prod_{i<j}\ell_{u_i}(r_i)$. For a block of $l$ bits form a table of $3^l$ field elements. For every pair satisfying
$$\lfloor u/2^{j+l}\rfloor=\lfloor v/2^{j+l}\rfloor,$$
add $w_j(u)w_j(v)$ to the cell with digit $u_{j+i}+v_{j+i}$ at position $i$ for $0\le i<l$. The digits index three polynomials
$$b_0=(1-X)^2,\qquad b_1=X(1-X),\qquad b_2=X^2.$$
Their tensor product gives exactly the product of the two key weights on these still-free bits. No factor two belongs on a mixed digit. Each ordered pair of key occurrences is already counted. [pcc:unverified]

### Recovering a round

Sum each future digit over its two Boolean inputs. This keeps cells 0 and 2 with weight one and discards 1. Let $A,B,C'$ be the three totals for the current digit. Then
$$g(X)=A(1-X)^2+B X(1-X)+C'X^2.$$
The two transmitted coefficients are $A$ and $A-B+C'$. Check $A+C'$ against the running claim. After receiving the challenge contract the first digit at that value. Repeat on the smaller table. This requires no division and handles challenges zero and one. It uses no challenge for a later round. [pcc:unverified]

At a block boundary the prover must include new pairs that previously differed in the Boolean suffix. Keeping only the first surviving pairs would give incorrect messages. It is also essential to retain the complete streams for the high bits, including keys with no partner in their high bucket. [pcc:unverified]

The implementation builds products by doubling small tables, related to [Vu et al., §5.1](https://cs.nyu.edu/~mwalfish/papers/allspice-oakland13.pdf#page=9). For related batching see [Thaler, §8.2](https://arxiv.org/pdf/1304.3812#page=38) on checking many inner products. We use a nonnegative total with an explicit range check. [pcc:unverified]

## The full traversal

The [Rust prover](proof.rs) uses the norm-one torus and the fixed coefficient fixture of #8385. It builds all 614,110,896 translated keys. A counting pass and a scatter place the low 32-bit words in contiguous buckets by the top 29 bits. A directory of $2^{29}+1$ offsets delimits them. The temporary original keys, directory and low words occupy 9,516,814,404 bytes together. [pcc:unverified]

| Low bits processed | Pairs agreeing above them | Ternary cells |
|---:|---:|---:|
| 0 | 2 | — |
| 11 | 1,294 | 177,147 |
| 22 | 2,630,224 | 177,147 |
| 32 | 2,691,920,134 | 59,049 |

1. Scan the quadruples against the directory, retaining pairs agreeing above the low 22 bits. This pass counts exact matches too. Use the subset agreeing above 11 bits for the first block. For the next block use the full retained set, after weighting by the first 11 challenges. There is a hard abort at more than $2^{23}$ retained pairs per worker. Even the total across all workers is below that cap. [pcc:unverified]
2. Regenerate the quadruples. Visit every pair in its common high bucket, using products from the first 22 challenges and adding to the 10-digit table. The first pass also examines these same candidates before filtering. The table reports pairs per cutoff. Both passes cost work. [pcc:unverified]
3. At 32 challenges, sum the weighted left keys into an array of $2^{29}$ field elements. Drop the left index. Generate the quadruples a third time to fill the other array using atomic modular additions. Fold the last 29 variables by pairing adjacent entries and checking the quadratic at each step. The two arrays use 8 GiB together. [pcc:unverified]

The four workers process disjoint quadruple index ranges by striding over the first index. Counts and field sums do not depend on thread order. These are array sizes, excluding allocator overhead and other state. The executable ran with a 14 GiB address-space cap. The fixed producer assumes the public number of equalities for its initial claim and checks it in the first pass. It stores low words instead of witness addresses. [pcc:unverified]

## What the independent check establishes

The [C++ verifier](verify.cpp) constructs the roots by ten rounds of taking inverse images of $x^2-2$ and normalizes signs. It stores 472,878 unordered pair sums in both orders. It forms each translated key by subtracting a pair from a translated singleton, and each positive quadruple by adding two pairs. Rust adds one final letter to a triple. Both implementations handle equal abscissae and infinity separately. [pcc:unverified]

The verifier splits each key into seven bytes and a five-bit chunk. It checks every active entry of its product tables against a direct bit product. Each stream update takes eight lookups, seven field products and one accumulation after key generation. This accounts for **20,772,080,154 field products** for weights alone. No key histogram is stored on the verifier side. [pcc:unverified]

The [final values](sums.csv) and [stage ledger](stages.csv) agree on the full panel. Both sides give $H_U(r)=1062053384370326734$, $H_V(r)=132506935380783329$, with product 392809907629552322 in the field. The verifier checks the pinned challenge schedule and every transition but does not independently generate the full polynomials. The original [enumeration](../p61_dickson_coefficients_20261215/diagnostics.txt) supplies a prior independent count for this orientation. [pcc:unverified]

### Deliberately difficult controls

On the first four axes the Rust code retained 49 pairs at each of the first three cutoffs. The C++ check expands all $480\cdot35$ pairs at every round. The [61 rows](tiny-proof.csv) agree, including the cases where the prescribed challenges are 0 or 1. Both final stream evaluations vanish. Altering a transition fails, and changing the last quadratic coefficient with final challenge zero passes that transition but fails the extra direct check. [pcc:unverified]

Since those early cutoffs happen to coincide, the [40-bit integer control](stress.rs) deliberately puts a pair across every differing bit. It includes duplicate keys on both sides. Its 1,980 pairs include eight equalities. The first three cutoffs retain 52, 96 and 136 pairs. It uses the same three block computations and reduces the dense suffix to eight bits. Direct expansion agrees at every round and gives the [nonzero final product](stress-stages.csv). This extra control was added after the tiny run. [pcc:unverified]

## Expected cost on a growing family

Here is a list-based bound for fresh batches. Take an odd prime order $r>7$ with $r=\Theta(p)$, $h=\Theta(p^{1/7})$, $b=\Theta(h)$ signed-axis pairs, and $s=\Theta(h)$ uniform nonidentity endpoints conditional on the alphabet. The expectation below needs the marginal laws only. Charge constant-time indexed word access and field operations. Use batched inversion for coordinate generation. With polynomial-cost arithmetic and addressing, allow extra factors polynomial in $\log p$ in bit work. [pcc:unverified]

Let $n=\lceil\log_2 p\rceil$ and choose $k$ with $z=2^{n-k}=\Theta(h^4)$. Index the quadruples by the high $n-k$ bits. For a fixed triple and quadruple, $Q_e-S$ is uniform except for one point. A high bucket contains at most $2^k$ keys and each has at most two point preimages. Thus the expected number of candidate pairs at this cutoff satisfies
$$\mathbb E K\le \frac{2^{k+1}sTC}{r-1}=O(h^4).$$
This allows arbitrary skew in the quadruple list. It uses no uniformity assumption on the individual keys from that list. Smaller low cutoffs only discard pairs. [pcc:unverified]

Scan the translated triples against the stable indexed quadruples. Count hits per row, charging each candidate. To send counts first, rescan in the same order and stream addresses. Partition the low $k$ bits into three roughly equal blocks. For each block regenerate or revisit the triples, checking every candidate in the bucket. Stream the updated coefficients directly, with no retained-pair cap. Prefix weights use at most $2^k=O(h^3)$ slots built by doubling. Each block needs at most $3^{\lceil k/3\rceil}=O(h^{\log_2 3})$ cells. Precompute the mapping from bit patterns to ternary indices. The dense tail uses $O(z)$ work by the geometric sum of fold lengths. [pcc:unverified]

This gives $O(h^4)$ expected work per batch and $O(h^4)$ storage, streaming all matches or retaining a single mixed witness per row. Explicitly generating the two lists already takes $\Omega(h^4)$ visits. We obtain $O(h^3)$ amortized expected work per endpoint with these assumptions. The fixed calculation instead indexes the smaller translated side and reuses early pairs. Its memory guard is specific to the recorded fixture. [pcc:unverified]

## Collection, limits and replay

On other alphabets a quadruple may sum to $O$. Count one pair for an infinity match. Both signs of that quadruple give mixed words since four equal letters cannot sum to $O$. The fixed census bound on repetitions need not hold. Instead a signed triple giving one specified point has at most $\binom{2b+1}{2}$ multisets, since its first two letters determine the third. Thus $J_e\le2\binom{2b+1}{2}C=O(h^6)$. Split into groups of at most $p-1$ divided by this bound, rounded down. Only a bounded number of groups is needed for $s=\Theta(h)$ as $p=\Theta(h^7)$. [pcc:unverified]

Fix an alphabet with mixed-hit fraction $\delta>0$. Partition independent uniform nonidentity draws into batches of $s$. The mean wait for $b+1$ hits is $(b+1)/\delta$ draws. Rounding up gives at most $(b+1)/(s\delta)+1$ batches in expectation. Reaching a batch is decided before its fresh draws, so conditional expected work multiplies by that expected batch count. A family bound requires control of the mean of $1/\delta$ or a separate charged restart rule. A positive mean of $\delta$ alone is insufficient. Interactive errors also accumulate over attempted proofs. [pcc:unverified]

| Rows in one batch | Separate verifier keys | Shared verifier keys |
|---:|---:|---:|
| 4 | 10,027,427,400 | 2,967,440,022 |
| 487 | 1,220,839,285,950 | 77,121,330,714 |
| 6,904 | 17,307,339,692,400 | 1,062,308,735,622 |

Only the first shared case was run. The others are arithmetic examples. The [cost ledger](bounds.rs) includes the inherited lower bound of 6,903.572 mean draws for a 487-credit policy. A batch of 6,904 gives no guarantee of that many hits. Even with constant hit density, the $h^4$ list cost exceeds the [proposed total budget](../p61_dickson_m7_20261127/PROOF_NOTE.md#conditional-cube-root-algorithm-gate) of order $h^{7/3}$. No full trial of relation selection, legal reordering, sparse dependency, retries or final target verification is included. Cold setup and online timing against matched Pollard rho remain open. [pcc:unverified]

### Offline reproduction

Keep the [pinned siblings](sources.sha256). Run **sha256sum -c SHA256SUMS** then **./replay.sh** with Bash, GNU tools, recent Rust and g++ with OpenMP and UBSan. Use **--small** for both small builds and both address checks, or **--verify** to add the full independent stream pass using the saved rounds. Default mode regenerates the complete proof as well. Allow 14 GiB address space, four workers and a 1,800-second timeout per large executable. No network or S3 dependency. [pcc:unverified]
