# From the P-61 counter to its first halt

15 December 2026 · [PR #8410](https://github.com/isogeny-labs/crypto/pull/8410) · [Proof map](PROOF_MAP.md) · [Axiom audit](audit.log) · [pcc:unverified]

**Lean now derives the cost of the executed path.** [PR #8409](../p61_tm2_cost_20261215/REPORT.md) assumed a sequence of increments and justified it by hand. Here the theorem starts from two gate values and a length register. It uses the published compiler, stack simulator, input recoder and Mathlib machine. The result includes existence of a halt and a bound on every halting run. [pcc:unverified]

![The three source observations and the four checked implications. L is the full input length.](layers.png)

[Figure source](layers.svg) · [Main theorem](Frames.lean#L40) · [Machine](Recoding.lean#L26) · [Controls](Controls.lean)

Let $L$ count input symbols including five separators. Under the three source conditions below, a single valid count takes at least $N+5L-5$ machine transitions, where $N>5.455\cdot10^{85}$. The cost $5L-5$ outside the full simulator is exact. The simulator contribution is a lower bound. The result applies to this construction even when the count is zero. [pcc:unverified]

**What remains written.** The match to the particular counting program and its three source conditions uses published definitions and lemmas. The theorem quantifies over the surrounding commands. It gives no time in seconds or general lower bound for other counters. [pcc:unverified]

## The precise inputs to the theorem

The [wire theorem](Frames.lean#L40) uses the actual [outer encoding](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L35_Challenge.lean#L13-L18) and [inner encoding](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L61_Challenge.lean#L20-L26). It fixes $p=2^{61}-1$, accepts any four natural numbers $a,b,x,y$ and a prefix of at most 70 bits. The four internal values are reduced modulo $p$. Define $\ell$ to be one plus the sum of the five internal bit lengths and the prefix length. [Lean proves](Frames.lean#L17-L36) $\ell\le376$ even for noncanonical outer inputs. The term $5L-5$ always uses the supplied input. [pcc:unverified]

Given this input and a [front end](Selector.lean#L62-L87), the only execution hypotheses are

1. the check leaves source scalar 10 nonzero,
2. after parsing and length testing, scalar 3 is nonzero, and
3. after preparation and framing, scalar 1400 equals $\ell$.

No path, witness, operation count or halting time is supplied. The [more general result](Result.lean#L41) only requires the last scalar to be at most 376. Its [boundary example](Result.lean#L63) sets that scalar to 376 and discharges all three assumptions for every input. This is a consistency check of the hypotheses. [pcc:unverified]

### Match to the published counter

Take the [seven-letter construction](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L138). The following table specifies the substitutions, in execution order. The gate tests and both rejection commands come from [cntTop](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L115_Top.lean#L34-L35) and [ccCmd](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Cc.lean#L16). [pcc:unverified]

| Argument | Substitution |
|---|---|
| Check | `gateCmd 1400 1 (hookCmd 7) 10 775` |
| Rejections | `zeroOut` in both positions |
| Parse and length | `loop 0 1 parseBody` and `lenCmd 7` |
| [Prepare and frame](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Ora.lean#L21) | `checkC 7` and `frameW' 1400` |
| [Leaf at index $i$](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L115_Look.lean#L23) | `dtree (probesL i) (tabCnt 7 i)` before shifting |
| [After lookup](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Eng.lean#L24-L25) | Copy scalar 1403 to 860, then `toBitsC 2 (6*T+1)` and `lenC 2` |
| [Long arm](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Eng.lean#L59-L63) | `cntLong 6 1400` |

The [dispatcher and shift](Result.lean#L7-L31) are included locally with attribution. Replay compares the declaration bodies with the pinned upstream lines. Their new namespace keeps the library import small. The proof uses the command constructors themselves. [pcc:unverified]

## Why the three conditions hold on the intended calls

This page gives the application argument that remains outside the Lean build. Take a nonsingular interval model over the public prime field with a valid affine target. Identity draws never call this machine. A miss on an affine point still calls it. [pcc:unverified]

**Validity.** The [source predicate](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L77_Top.lean#L103-L112) asks for primality, nonzero discriminant and an affine nonsingular point. The [gate construction](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L80_Hook.lean#L25-L30) used by the final theorem supplies its flag specification. In the [valid branch](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L115_Top.lean#L45-L59) the first flag is nonzero and parsing produces the configuration for the supplied prefix. This is the first observation. [pcc:unverified]

**Length.** The [word length](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L61_Facts.lean#L22-L29) uses the least $B$ such that $p\le B^7$. Here $420^7<p<421^7$, so $B=421$ has nine bits. Seven letters with one sign bit each give 70 bits. For any prefix up to that length, the [length test](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Cc.lean#L27-L45) supplies a nonzero flag and preserves the configuration. It requires no positive answer. This gives the second observation. [pcc:unverified]

**Frame.** Apply [pre_frame'](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Frame.lean#L90-L99) to that configuration and the same prefix. Its frame invariant includes [the length in local scalar zero](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L80_Orc.lean#L13-L16). Unshifting by 1400 reads scalar 1400. The [reduction](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L70_Red.lean#L13-L14) and [length definition](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L65_Rate.lean#L29-L31) give exactly the expression in [lengthAt](Frames.lean#L21). This gives the third observation. [pcc:unverified]

The program then compares this length to [the threshold](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Hr3.lean#L67-L68) for $r=6$. With the [size coefficient](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L65_Fam.lean#L18-L19) and [quadratic term](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Count.lean#L197-L199), the value checked in Lean is

$$T=\max(18\cdot7^2+3\cdot7+1,4(1544832\cdot7)^4)
=54698721961685319700451426304.$$

The [final source reduction](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_Source.lean#L25-L43) wraps the program with output array 2 and uses the same recoding machine. This identifies the particular construction under review. A faster machine satisfying the same output specification would require a separate analysis. [pcc:unverified]

## How the cost reaches the first halt

**Source to registers.** The [source charge](Source.lean#L7) counts literal assignments on the selected branches outside loops. A reset followed by $k$ increments gives charge $B(k)=k(k+3)$ by [literal](Charge.lean#L14). In a sequence, both the source and register programs compute the actual state left by the first command, even when its charge is zero. Compiler correctness supplies the new state relation. In a conditional it identifies the tested scalars with the register values. Induction thus bounds the source charge by the register charge, including after the prologue. [pcc:unverified]

**Registers to stacks.** For old value $j$, [get and move](Atomic.lean#L6) leave $j$ marks, push one and transfer $j+1$. The selected cost is $1+2(j+1)+1=2j+4$. The [zero](Atomic.lean#L18) and [less-than](Less.lean#L10) proofs follow the actual read and the clearing of scratch stacks. The memory representation may change while preserving the values. The [simulator proof](Simulation.lean#L21) uses the preceding command's state guarantee and proves the cost inequality on the selected child. No step comparison is needed on the body of a loop because the lower charge there is zero. [pcc:unverified]

**Selector.** The [shape theorem](Result.lean#L31) identifies the shifted recurrence by reduction. The [guard](Selector.lean#L47) writes $T$, followed by indices $T-1$ through $\ell$ inclusive. Consecutive differences of $F(n)=n(n-1)(n+4)/3$ equal $B(n)$. This gives the following minimum for the selected operations over permitted lengths. The full simulator can spend more. [pcc:unverified]

$$\sum_{k=\ell}^T B(k)=F(T+1)-F(\ell)\ge N=F(T+1)-F(376).$$

**Stacks to first halt.** The two intermediate stacks contain $2(L-5)+5$ symbols in total. [Reassembly](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L77_Q.lean#L75-L77) costs twice that number plus three, giving $4L-7$. The [exact run](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L77_Run.lean#L71-L81) charges $L+2$ for input and the last transition. A [halted state](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/Computability/TuringMachine/StackTuringMachine.lean#L166-L171) has no successor, so an earlier halt would preclude the present final configuration. Lean proves [existence and the exact clock identity](Recoding.lean#L62-L84) for every register program $P$ and input. [pcc:unverified]

$$u+5=5L+\operatorname{cost}(\operatorname{fullP}(P),\operatorname{initStacks}(\text{inner input})).$$

## Controls and reproduction

The [five source controls](Controls.lean#L7-L16) use threshold four and empty continuations. They price the literal assignments, including the two gates and the frame length assignment when reached. Both successful gate assignments cost four each. This differs from the earlier count restricted to the threshold guard and selector. [pcc:unverified]

| Gate values | Frame scalar | Charged events | Explanation |
|---|---:|---:|---|
| 0, unused | unused | 0 | First rejection |
| 1, 0 | unused | 4 | Length rejection |
| 1, 1 | 2 | 74 | $8+10+56$ |
| 1, 1 | 3 | 72 | $8+18+46$ |
| 1, 1 | 4 | 64 | $8+28+28$, long arm |

The [empty wire control](Controls.lean#L17) checks that the five separators add 20 transitions outside the simulator. A negative compilation check rejects charging a rejected path as 74. The [previous minimum](../p61_tm2_cost_20261215/ledger.csv) is compared with this study's integer by an isolated probe. None of these tests runs the astronomical P-61 program. [pcc:unverified]

### Replay from this directory with Lean 4.35.0

On GNU/Linux with Git and Lean 4.35.0 (or elan), fetch the [pinned packages](lake-manifest.json) from GitHub and the public Mathlib cache. No S3 access is needed. After setup use the last command alone. [pcc:unverified]

```sh
lake exe cache get
./replay.sh
```

The [script](replay.sh) builds the 11 modules, checks the [pinned sources](upstream.sha256), matches [32 named axiom reports](axioms.log) and [81 audited declarations](audit.log), then invokes the kernel checker. Use `./replay.sh --fresh` to replay the main theorem and its imports from an empty environment. The other two modules are checked from imports. [pcc:unverified]

A complete machine-checked application still needs the concrete front-end substitution and the three observations on the published implementation. The [previous finite estimate](../p61_tm2_cost_20261215/REPORT.md) remains a lower bound for that construction. Measured one-target cost and a matched comparison remain open. [pcc:unverified]
