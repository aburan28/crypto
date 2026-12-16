# How many triples must a seven-sum test inspect?

15 December 2026 · [PR #8378](https://github.com/isogeny-labs/crypto/pull/8378) · [Costs](cost.csv) · [Covers](frontier.csv) · [Tiny controls](tiny.csv) · [Offsets](directory.csv) · [Density](density.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Proposed results for review.** For the P-61 Dickson alphabet a fixed list of **17,006,436** triples suffices for a complete decision, versus 153,056,304 in a full split. It requires a large table. Under a 16 GiB cap on the specified index arrays, a different list uses **81,134,864** probes per miss. This is optimal within a finite search over balanced color rules with a particular directory. Neither list was run on a P-61 input. [pcc:unverified]

![Each point is undominated for its own number of colors. The staircase shows the best slot count across all four searches at each probe budget. Both highlighted points obey their respective array limits.](frontier.png)

[Vector chart](frontier.svg) · A separate proposed inequality gives at least **10,224,399** probes per miss in the broader formal cover model. The proof passes through a bound on the density of triples meeting every seven-set. The density argument and its limits are on pages 5–8. [pcc:unverified]

### Decision being priced

Use the [public P-61 fixture](../p61_dickson_m7_20261127/REPORT.md) and its supplied odd prime order $r=2305843010027268529$. The alphabet consists of $q=972$ letters in $b=486$ opposite pairs called axes. An ordered word is legal if every addition after the first avoids both signs of the running point. The [whole-word criterion](../p61_chord_support_20261215/REPORT.md) identifies a hit at a nonidentity point with a seven-letter representation containing at least two different letters. Such a word is called mixed. A legal ordering may require replacing letters. [pcc:unverified]

The initial question of [#8377](../p61_dickson_prefix_20261215/REPORT.md) is whether there is a hit. We price a direct decision. The test need not compute the number of words or classify a prescribed prefix. [pcc:unverified]

## Two simple covers

Write each signed letter as a positive or negative coordinate unit. A net is the sum of the units as an integer vector. Its norm is the sum of the absolute coordinates. The image of a net under the group map is its point sum. A formal cover consists of a list $L$ of odd nets of norm at most three and a table $R$ of even nets of norm at most four. Every odd net of norm at most seven except $7a$ for signed letters $a$ must be a sum of one member of each. This stronger condition certifies coverage even before identifying equal group images. [pcc:unverified]

At a nonzero input $t$, a probe for $u\in L$ tests whether the complementary point $t-u$ has an entry in $R$, writing $u$ also for its image. Disallow the pair $3a,4a$ with the same signed letter. Test the list until a valid pair is found or it ends. Any retained pair gives a mixed seven-letter word by padding shorter nets with cancelling pairs. Conversely a mixed word cannot have net $7a$, so its net is covered. This proves exact support. [pcc:unverified]

### The two lists

Color the axes in equal blocks. Each sign inherits its axis color. A monochromatic net uses just one block.

- **A.** Three blocks. List all monochromatic nets of norm exactly three. Store every even net of norm at most four, including zero.
- **B.** Two blocks. List every odd net of norm at most three. Store just the monochromatic nets of norm exactly four.

For a required net of odd norm $\ell$, choose a color of largest multiplicity and retain up to $h$ of its letters, where $h=3$ in A and $h=4$ in B. If short, repeat one of the retained letters to reach $h$. With $m$ the smaller of $h$ and the largest color multiplicity, the residual norm is $\ell+h-2m$. In A, $m\ge(\ell-1)/2$, and in B, $m\ge(\ell+1)/2$, by pigeonhole for $\ell=1,3,5,7$. Thus the other half fits. This argument includes every repetition pattern. [pcc:unverified]

### Collisions and signs

The [radius-three census](../p61_dickson_multiplicity_20261215/spectrum.csv) gives distinct images on the list side. Store the four-letter side up to negation, with the identity treated separately. A nonzero key is an abscissa. If multiple nets share a key, prefer one other than a pure fourfold. There is at most one pure pair per key since multiplication by four is injective. Both orientations of any stored net are available. Only when $u=3a$ and **the oriented residual equals $4a$** is a second representation needed. For each of the 486 pure pairs, flag whether the chosen table has a nonpure entry with the same key. A zero residual is allowed in A and the histogram search. B omits zero, since no norm-four net maps to it. The opposite residual $-4a$ is allowed. [pcc:unverified]

## Choosing both sides together

Restrict the search to $c=1,2,3,4$ balanced blocks, assigning the extra axes to the first blocks. Include **all** shorter nets on both sides. For each side choose which color histograms to allow at its maximum norm, taking all nets with each selected histogram. A histogram records the number of letters of each color after formal cancellation. [pcc:unverified]

For each seven-histogram $h$ there must be selected histograms $a,d$ of sizes three and four with $a+d=h$. Necessity follows by realizing $h$ on seven distinct axes. Covering such a net leaves no room for cancellation. Sufficiency also holds for shorter nets. Pad a shorter net to length seven by cancelling pairs, split the actual letters by the selected histograms, then cancel inside each side. A side that shortens is allowed automatically. [pcc:unverified]

The number of signed nets at positive norm $j$ on $s$ axes is
$$N_j(s)=\sum_{i=1}^j 2^i\binom{s}{i}\binom{j-1}{i-1},\qquad N_0(s)=1.$$
Choose axes, signs and a positive composition. Multiply these counts over colors for the cost of a histogram. In particular $N_3(q/2)=(q^3+2q)/6$ and $N_4(q/2)=(q^4+8q^2)/24$. For selected costs $l_3,d_4$, list length and nonzero formal table pairs are [pcc:unverified]
$$P=l_3+972,\qquad K=(d_4+472392)/2.$$

### Exact finite minimization

Monochromatic histograms on each side are forced. For each remaining list choice, reject it if some $h$ has no possible complement. Otherwise let $C_d$ contain all $h$ covered by adding $d$ to that list. For the remaining set $X$ choose any $h\in X$ and compute
$$F(X)=\min_{d:\ h\in C_d}\big(\mathrm{cost}(d)+F(X\setminus C_d)\big),\qquad F(\varnothing)=0.$$
Some selected $d$ must cover $h$. Removing its entire contribution prevents charging it twice. This proves the recurrence by induction. [pcc:unverified]

The [search](frontier.rs) checks all 65,536 four-color list choices after fixing the four required histograms. Of these 65,507 were feasible. It repeats the search for fewer colors and cross-checks by exhaustive table enumeration through three colors. It retains cost pairs undominated at each color count. The [98 rows](frontier.csv) record example masks in hexadecimal. Bit zero denotes the first histogram in increasing lexicographic order. The flat cap uses masks **b07ff** and **6c904c831**. The compact cap uses **b07ef** and **74304d931**. All four masks use four colors. [pcc:unverified]

## Pricing the table and the missed draws

The table reserves $K$ slots before any image collisions. A simple sorted array charges eight bytes per nonzero pair. For a 61-bit key an alternative stores its low 32 bits in the bin determined by the high 29 bits. Both directory variants require $K\le2^{32}-1$. Handle the identity separately. [pcc:unverified]

- **Flat.** Use $2^{29}+1$ absolute 32-bit boundaries. The array charge is $4(K+2^{29}+1)$ bytes.
- **Compact.** Group 256 bins. Each group uses a 32-bit base, a 32-bit page number and 256 relative 16-bit offsets. For a group with at least 65,536 slots, use an extra page of 256 full 32-bit offsets. At most $\lfloor K/65536\rfloor$ groups need one. The charged peak is
$$520\cdot 2^{21}+1024\lfloor K/65536\rfloor+4\max(K,2^{29})\text{ bytes}.$$

Budget two passes over the $K$ proposed pairs. First count by bin and form cumulative ends. In the compact case release the count array before allocating suffixes. On the next pass each placement decrements its end, leaving starts. Sort inside bins. Include generation of both streams, allocation, sorting and comparisons in a time measurement. At the selected compact point the charge is **16,892,196,216 bytes**, with 287,672,968 bytes left below 16 GiB. This is an array bound. Process overhead, flags, the list and witness storage are separate. The list may also be regenerated. [pcc:unverified]

### One block with one credit per successful draw

For $N=r-1$ and $H$ supported inputs, draw independently and uniformly with replacement from the nonidentity points. Expected misses before 487 hits equal $487(N-H)/H$. Each miss costs exactly $P$ probes under these rules. Each hit costs between one and $P$. Use $390292604\le H\le162661510119210228$ from [#8376](../p61_dickson_multiplicity_20261215/bounds.csv). [pcc:unverified]

| Schedule | Probes per miss | Table pairs | Miss probes, lower bound |
|:-----------------|---------------:|---------------:|------------------:|
| Full | 153,056,304 | 18,596,577,132 | 982,096,887,961 |
| A | 17,006,436 | 18,596,577,132 | 109,123,031,423 |
| B | 153,056,304 | 2,324,601,666 | 982,096,887,961 |
| Flat cap | 88,279,672 | 3,353,897,614 | 566,452,925,333 |
| Compact cap | 81,134,864 | 3,935,048,030 | 520,607,746,020 |

[Complete ledger](cost.csv) · The last column rounds down a lower bound on the expectation using the upper bound on $H$. The caps minimize list length over the stated histogram search using the specified worst-case array charges. A and B omit one side's shorter nets and are priced separately. One probe is a logical membership test. The width of the bin and the cost of producing its key matter in practice. [pcc:unverified]

## A lower bound for any formal triple list

Drop all color rules. Retain the requirement of covering **every** mixed formal seven-net before group evaluation. A net of norm seven can only be split as a submultiset of three and the remaining four, with no cancellation. Hence the norm-three list alone must meet every multiset of seven signed letters with no opposite pair, other than pure sevens. Giving away the table cannot avoid this obligation. [pcc:unverified]

### From repetitions to a hypergraph

Let $T$ be the number of norm-three list members. We can impose all pure triples without increasing $T$ for this necessary condition. If $aaa$ is missing, every $aab$ with $b\ne\pm a$ is forced by six copies of $a$ and one $b$. Add $aaa$ and remove one such $aab$. A newly missed multiset would contain exactly two copies of $a$ and five of $b$, since any third symbol $c$ would supply $aac$. But either $bbb$ or, in its absence, the forced $bba$ covers it. Repeat for each missing pure. [pcc:unverified]

Write $\tau$ for the limiting minimum fraction of triples of distinct vertices meeting every seven-set. This limit exists because restriction to a uniform smaller vertex set preserves coverage and the expected fraction, so the minima are nondecreasing and bounded. [pcc:unverified]

Choose one orientation per axis independently and fairly. Replace each of the $b=q/2$ chosen letters by $m$ distinct copies. Select a triple of copies if its multiset of underlying letters belongs to the list. This meets every seven-set, even when all underlying letters are equal. Write $D_3,D_2$ for the numbers of list triples on three and two axes after the pure adjustment. The expected number of triples is
$$D_3\,m^3/8+D_2\,m\binom m2/4+b\binom m3.$$
The factors are the probabilities of selecting the required signs. Divide by $\binom{bm}3$ and let $m$ tend to infinity. Since $D_3+D_2+q=T$, this gives [pcc:unverified]
$$\tau\le(6T-2q)/q^3,\qquad T\ge q^3\tau/6+q/3.$$

The classical de Caen bound $\tau\ge1/15$ gives $T\ge10\,203\,992$. We propose below that $\tau>167/2500$, giving **at least 10,224,399**. The three-block value 17,006,436 would be optimal if $\tau=1/9$. We do not assume that conjecture. See [Keevash, Hypergraph Turán Problems, §9](https://people.maths.ox.ac.uk/keevash/papers/turan-survey.pdf#page=23) for de Caen's argument and the Keevash–Mubayi constructions, including three directed two-cycles on six parts. No priority claim is made. [pcc:unverified]

## An inequality from independent extensions

Take a sequence of triple systems meeting every seven-set, with the number of vertices tending to infinity and density tending to $\tau$. Sample vertices independently with replacement. Write $H_{ijk}$ for the zero-one indicator that the three sampled vertices at positions $i,j,k$ form a selected edge. Coincident vertices in an edge give zero. All the calculations below are expectations on finite samples followed by a subsequential limit. Take a common convergent subsequence for the finitely many bounded statistics. In particular $p=\mathbb E H_{123}$ tends to $\tau$. We use the same symbols for limits when clear. [pcc:unverified]

Let $i_j$ be the probability of no edge on $j$ positions. In the limit $i_7=0$, since a repeated vertex has probability tending to zero. Put $e_j=i_{j+1}/i_j$ while $i_j>0$. Define
$$d_{12}=\mathbb E_3 H_{123},\quad
V=\mathbb E(d_{12}-p)^2,\quad
D=\Pr(H_{123}H_{124}=1,\ H_{134}=0).$$
A subscript on an expectation indicates which fresh positions to integrate out. The statistic $D$ measures a failed implication between two overlapping edges and a third edge. [pcc:unverified]

For $j+1$ positions, let $a$ be the number of single deletions leaving no edge. When an edge is present only deletions inside that edge can succeed, so $a\le3$. Otherwise $a=j+1$. Thus
$$\mathbb E[a(a-1)]\le2(j+1)i_j+(j+1)(j-2)i_{j+1}.$$
For an ordered pair of different deletions, both must extend the same independent $j-1$ positions. The conditional extension probability has mean $e_{j-1}$ on those independent positions. Squaring and applying Jensen gives the lower bound $j(j+1)i_j e_{j-1}$. Hence
$$1-e_j\le\frac{j}{j-2}(1-e_{j-1}).$$

### Retain the slack on four positions

At $j=3$, let $s$ count selected edges on the four positions. Then $a=4-s$ and
$$12((1-p)^2+V)=8(1-p)+4i_4-2\Pr(s\in\{2,3\}).$$
Indeed the left side integrates the squared probability of avoiding an edge on a pair. On the right the subtracted slack follows by checking $s=0,\ldots,4$. By exchangeability the conditional fault probability is $s(s-1)(4-s)/24\le1/4$, nonzero only for $s=2,3$. Therefore $1-e_3\le3p-(3V+2D)/(1-p)$ when $p<1$. [pcc:unverified]

## Why four edge implications matter

Multiply the extension factors for $j=4,5,6$ to get five. Stop at the first zero density if earlier, in which case the product is smaller and the same bound holds. Since the last deficit is one,
$$15p\ge1+5R/(1-p),\qquad R=3V+2D.$$
We now bound how small $R$ can be. This is the extra step beyond using $p\ge1/15$. All indices in the rest of the proof refer to independent sample positions. [pcc:unverified]

### A weighted intersection

Suppose $1/15\le p\le167/2500$, hence $p<0.067$. Put $u=0.071$, $w_{ij}=\min(1,u/d_{ij})$, taking weight one at degree zero. Define
$$J=\mathbb E_5[H_{125}H_{345}w_{15}w_{35}].$$
Conditioning on position 5 before averaging the two pairs and applying Jensen gives
$$\mathbb E J\ge(\mathbb E\min(d_{12},u))^2
\ge p^2-\frac{pV}{2(u-p)}.$$
Indeed $(d-u)_+\le(d-p)^2/(4(u-p))$ by completing a square. Expand $(p-\mathbb E(d-u)_+)^2$ and drop the final nonnegative square. Integrating position 4 and using $d_{35}w_{35}\le u$ gives $\mathbb E[JH_{123}]\le u\mathbb E d_{12}^2=u(p^2+V)$. Consequently [pcc:unverified]
$$(1-u)p^2\le\left(u+\frac{p}{2(u-p)}\right)V+
\sqrt{\mathbb E[J^2(1-H_{123})]}.$$

### The four implications

Expanding $J^2$ uses positions 5 and 6. On its positive terms the four edges $125,126,345,346$ are present. If $123$ is absent at least one implication below fails. Each has the fault probability $D$ before imposing other edges or weights. [pcc:unverified]

| Required edges | Consequence | Extra edges used for the bound |
|:------------------|:--------------|:---------------------------------------|
| 125 and 126 | 156 | Handle the first two together |
| 345 and 346 | 356 | Handle the first two together |
| 156 and 356 | 135 | 125 and 345 |
| 125 and 135 | 123 | 156 and 345 |

Proceed in this order and stop at a failed implication. For each of the last two branches retain the failed implication, the two extra edges in its row and $w_{15}w_{35}$, dropping all other factors. Positions 2 and 4 are fresh for the third fault’s extra edges, positions 6 and 4 for the last. In both cases $w_{15}w_{35}d_{15}d_{35}\le u^2$ bounds their integrated contribution. The two faults cost at most $2u^2D$. [pcc:unverified]

## Closing the density bound

For the union of the first two faults we can drop the absence of $123$. Condition on 5 and 6 and put
$$X=H_{125}H_{126}w_{15}w_{16},\quad
G=\mathbb E_{12}X,\quad C=\mathbb E_{12}[XH_{156}],\quad B=G-C.$$
Here $\mathbb E_{12}$ integrates positions 1 and 2. The other pair, 3 and 4, is independent with the same conditional law. Therefore the weighted union has mass $\mathbb E(G^2-C^2)$. Integrating 2 first gives $G\le u$ and $C\le u d_{56}$. Also $\mathbb E B\le D$ and $\mathbb E B^2\le uD$. Cauchy–Schwarz gives [pcc:unverified]
$$\mathbb E(G^2-C^2)\le u\mathbb E[B(1+d_{56})]
\le u((1+p)D+\sqrt{uVD}).$$

### Exact numerical contradiction

Use $\sqrt{uVD}\le0.035D+uV/0.14$. Including the last two faults and writing $D=(R-3V)/2$, the quantity under the square root on page 7 is at most
$$aR-b_0V,\quad a=u(1+0.067+2u+0.035)/2=0.044162,\quad
b_0=3a-u^2/0.14>0.09647.$$
Since $167/2500=1/15+1/7500$, the extension bound gives
$$0\le R\le3(1-p)/7500\le14/37500.$$
The coefficient of $V$ outside the root is less than 9. Consequently
$$(1-u)p^2\le9V+\sqrt{a(14/37500)-0.09647V}
\le\sqrt{a(14/37500)}<0.004061.$$
The middle inequality holds because the expression decreases for $V\ge0$ in its domain. The magnitude of the root's slope starts above $0.09647/(2\cdot0.004061)>9$. Yet $(1-u)p^2\ge0.929/225>0.004061$. This contradiction proves the proposed strict bound. [pcc:unverified]

### What would evade this lower bound?

The result concerns covering each formal mixed net at length seven, then testing each listed triple on every miss. A method can exploit equal group images to discard formal nets, prove rejection from the input before completing a list, or compute a different aggregate. The argument supplies no lower bound for those methods. Even the weaker classical bound already rules out a small exhaustive list here. [pcc:unverified]

## Checking the controls and interpreting the costs

Run **sha256sum -c SHA256SUMS** and **./replay.sh** here with recent Rust, Bash and GNU utilities. The five fixed checks compile twice with overflow checks, with 180 seconds and a 2 GiB address-space cap per executable. No random inputs, external data or S3 are required. The [PDF build](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Attempts to falsify the model

- The [cyclic controls](tiny.rs) compare A and B against all legal ordered words of length seven in eight fixed groups. Each split covered all **5,334** required formal nets across the fixtures and matched all supported residues. The reference visited 4,139,152 legal words. Accepting pure sevens added 12 false residues per split. [pcc:unverified]
- Ties matter. With labels $1,16,61$ modulo 1009, $4\cdot16=3\cdot1+61$. Keeping only the pure fourfold in B loses both signs of 112. The nonpure entry can accompany three copies of 16. A separate control modulo 10009 gives a pure-first loss on A's table side. Preferring a nonpure representative preserved support throughout. See [tiny.csv](tiny.csv). [pcc:unverified]
- The [offset controls](directory.rs) compare forward relative positions with independently computed absolute boundaries. They check 46,656 small arrays and 33 full-width fixtures, including totals of $2^{32}-1$. All [297,600 bin conversions](directory.csv) passed. The full P-61 index was never allocated. [pcc:unverified]
- The [density checks](density.rs) exhaust the $2^{20}$ triple systems on six labeled vertices, check the four-position identity and verify the rational thresholds. This validates local implications and constants. The asymptotic proof still needs external mathematical review. The research-KB executable was unavailable. The sources reviewed here establish context and do not certify novelty. [pcc:unverified]

### Remaining charges

The [ledger](cost.rs) gives a floor of **65,605,598,572** expected miss probes even for the general formal-list bound. It counts the first 487-credit block, with no early dependency. A key-only table still needs witness recovery. One option retains successful probes and scans the proposed table pairs again after collection, as in [#8373](../p61_exact_replay_20261215/REPORT.md). Charge up to $K$ further pair generations for this pass, plus matching and storage. Check orientation, reconstruct a legal word, verify the sum and assemble each row. Include all setup, failed inputs, dependency tests, matrix work, restarts and final verification in a cold run. There is no measured P-61 solve or comparison with matched rho here. [pcc:unverified]
