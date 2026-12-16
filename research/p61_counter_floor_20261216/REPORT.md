# What one P-61 count costs

**The published counting program needs more than $5.45\times10^{85}$ machine transitions even to return zero on a valid example.** Lean checks the output, the lower bound and a subexponential upper bound for the same machine. The number comes from the way the compiled program writes constants before it consults its table. [pcc:unverified]

**Which program?** We use the [seven-letter construction](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L138) and its stated compilation path to a Mathlib stack machine (TM2). [PR #8410](../p61_compiler_20261215/REPORT.md) left a program match and three register values to check by hand. [This proof](ConcreteFloor.lean) checks all four. The caller supplies just the input conditions. [pcc:unverified]

![A small selector pays for writing the threshold and two more numbers.](floor.png)

**What triggers the bound?** Take $p=2^{61}-1$, a nonsingular short Weierstrass curve, an affine point on it and up to 70 prefix bits. For an outer input of $L$ symbols, including its five separators, every halt takes at least $N+5L-5$ transitions. The [exact value of $N$](../p61_compiler_20261215/Selector.lean#L89-L94) is the cost we can certify from the selector alone. [pcc:unverified]

**What does this rule out?** The existence of a small asymptotic exponent gives no useful finite budget here. The bound applies to this compilation of this particular program. Other implementations can have different costs. The proof gives no conversion to elapsed seconds. [pcc:unverified]

[Proof map](PROOF_MAP.md) · [Input theorem](Certified.lean) · [Public example](Calibration.lean) · [Audit](audit.log) · [Diagram](floor.svg)

## Where the transitions go

**Two checks precede the lookup.** The first accepts the curve and affine point. The second checks the prefix length. Since $420^7<p\le421^7$, each of seven positions uses nine bits for the label and one for the sign. The [length test and frame](FrameLength.lean) leave the reduced input length $\ell$ in register 1400. Reducing the four supplied values modulo $p$ gives $\ell\le376$ even for a longer outer encoding. [pcc:unverified]

**The selector counts down.** It writes the threshold $D=4(1544832\cdot7)^4$ and takes the short branch. The [literal program](LookupMatch.lean) then writes $D-1,D-2,\ldots,\ell$ in order. Testing strict inequality after the write includes the equality case. The proof needs no information about the selected table entry. [pcc:unverified]

With $j$ marks present, an increment takes at least $2j+4$ transitions for a push and a transfer. Writing $k$ from zero therefore costs at least $k(k+3)$. Keeping only the common range from 376 through $D$ gives the following sum. [pcc:unverified]

$$
F(n)=n(n-1)(n+4),\qquad
N=\sum_{k=376}^{D} k(k+3)=\frac{F(D+1)-F(376)}{3}.
$$

The [recoder](../p61_compiler_20261215/Recoding.lean#L72) adds $5L-5$ steps. The rest of the program can only increase the cost. In particular, precomputing the table answers would leave the same selector charges if the machine still performed these writes. [pcc:unverified]

**A zero answer.** The public seed has $x=0$ and $y=1304386117764703670$. Start the prefix with three ones. The first label would be at least 448, contradicting its upper bound of 420. [Lean checks](EmptyExample.lean) this for any choice of the target. With 70 ones at the seed, $L=317$ and the empty output word encoding zero takes at least $N+1580$ transitions. [pcc:unverified]

**Positive answers.** [The same cost result](Certified.lean) covers every nonzero scaling of every affine target on the test curve. By [PR #8440](../p61_interval_density_20261216/REPORT.md), at least 115,292,150,460,684,698 scales each have at least 2,882,303,746,333 distinct targets with a positive empty-prefix count. The target sets may vary with the scale. [pcc:unverified]

## How the rate and the floor coexist

**One clock for one machine.** The [upper bound](LiteralRate.lean) provides a function $T$ of the outer input length. On every structured input the machine halts with the correct encoded count in at most $T(L)$ transitions. For every positive integer $d$ there is a natural number $C_d$ such that [pcc:unverified]

$$T(L)\le C_d\,2^{\lfloor L/d\rfloor}\quad\text{for all lengths }L.$$

The empty prefix at the seed gives five bit lengths of 61, 61, 59, 0 and 61. The five separators bring $L$ to 247. For $d=42$ the exponential factor is only 32. [Lean proves](Calibration.lean) that every such clock for this program must satisfy [pcc:unverified]

$$
32 C_{42}\ge T(247)\ge N+1230,\qquad
C_{42}\ge\left\lceil\frac{N+1230}{32}\right\rceil>1.70\times10^{84}.
$$

This explains why the [existential rate](../p61_interval_rate_20261215/REPORT.md) alone cannot price a P-61 query. A different machine satisfying the same rate statement would need its own analysis. [pcc:unverified]

**Small checks.** A [Rust control](controls.rs) walks the selector for thresholds 1 through 48, both gate flags and lengths from zero through two above each threshold. It compares all 5,280 traces with finite sums. Charging skipped literals changes 1,222 charges. Replacing the strict comparison with an inclusive one changes 1,128. [Results](controls.csv) count selected writes only. [pcc:unverified]

**Replay.** Keep the sibling sources in [the manifest](sources.sha256). From this directory with Lean 4.35.0, Git, Rust and GNU/Linux, run [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~

The [script](replay.sh) verifies hashes, reproduces the CSV and compares both the axiom audit and the kernel replay. It needs no S3. Cold setup, witness checks, relation collection, linear algebra and final verification remain unmeasured. There is no end-to-end speed estimate here. [pcc:unverified]
