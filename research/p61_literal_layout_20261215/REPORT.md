# How large is the flat P-61 counter?

15 December 2026 · [PR #8414](https://github.com/isogeny-labs/crypto/pull/8414) · [Proof plan](PROOF_MAP.md) · [Lean audit](audit.log) · [pcc:unverified]

**The last two levels of a single probe tree force at least $d+106$ bits per fixed-width label.** Here $d=7(T-1)$ is the number of probes in the deepest tree of the [published seven-letter construction](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L138). The earlier [leaf calculation](../p61_tm2_cost_20261215/REPORT.md) gave $d+11$. The [new theorem](Width.lean) covers all declared labels of the compiled program, including the ones that no input visits. [pcc:unverified]

![The last two read levels in the largest tree.](levels.png)

[Figure source](levels.svg) · [Read cost](ReadLayout.lean) · [Probe suffix](LastLevels.lean) · [Program placement](Placement.lean)

**Why the address matters.** A read names a cell using a base address. This compiler writes the address in unary. The flat layout therefore contains long sequences of pushes, even in branches a query never enters. Even replacing every stored answer by zero would leave those reads in place. [pcc:unverified]

**What this tells us about setup.** A builder which emits one record for each flat position must emit at least the number of records derived below. The mathematical machine can instead be specified by formulas. This proof leaves the costs of lazy evaluation, sharing, compression and removing unreachable positions open. [pcc:unverified]

## Counting positions in the compiled program

Let $T=4(1544832\cdot7)^4$ and $n=T-1=54698721961685319700451426303$. [Index arithmetic](Width.lean) uses the [parent threshold certificate](../p61_compiler_20261215/Selector.lean). The seven-letter tree for $n$ has depth $d=7n$. The [earlier source analysis](../p61_interval_cost_20261215/REPORT.md) counted the syntax of these trees. Here the unit is a position in the [compiled flat layout](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/SProg/Compile.lean#L33-L39). [pcc:unverified]

**One read.** For shifted array $a$ and fixed offset $i$, the [compiler](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Copied/PlibCore.lean#L598-L610) generates a load with base $B+a+si$, where $s$ is the array stride. The [layout](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Copied/PlibTop.lean#L835-L839) has $s$ equal to the number of source array slots plus three for output array two. Since array $a$ requires at least $a+1$ slots, $s\ge a+4$. A [load](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Simulate/Instr.lean#L214-L217) contains a [push sequence](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Simulate/Ops.lean#L68-L70) of that base length, hence at least $(a+4)i$ positions. [pcc:unverified]

**Both children.** The [partial count](Reads.lean) retains this contribution for reads, adds across sequences and both arms of conditionals, and assigns zero to the other cases. [Compiled](ReadLayout.lean) bounds it by the size of the recoded stack program. A branch is counted here because its instructions occupy space, regardless of the path taken. [pcc:unverified]

**The last two levels.** The [probe order](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Look.lean#L25-L40) ends with $(6,n-1),(6,n)$. Shifting the array by 1400 gives $a=1406$. Each of the $2^{d-2}$ prefixes has one read at $n-1$ and two at $n$. The [dispatcher](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L92_Tree.lean#L40-L42) includes this tree even when the supplied input is short. Thus the flat size $S$ satisfies
$$
 S\ge 1410(3n-1)2^{d-2} > 2^{d+105},
$$
where $1410(3n-1)>2^{107}$. [pcc:unverified]

**Label width.** The [machine labels](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L77_Rec.lean#L15) include $S$ flat positions, a halt instruction label and six recoder labels. Injectivity into $2^w$ names requires $S+7\le 2^w$. The proved bound is $w\ge382891053731797237903159984227$. It counts bits per label in a code for this complete type. [pcc:unverified]

## Controls and replay

**Small trees.** The [four controls](Examples.lean) compile the original tree constructor with array zero shifted by one, output array two, and the same wrapper and recoder as the bound. Each answer is constant over its tree. The kernel evaluates both the partial count and the full flat size on these examples. [pcc:unverified]

| Offsets in order | Leaf answer | Read contribution | Flat positions |
|:---|---:|---:|---:|
| 1 | 0 | 5 | 178369 |
| 1, 1 | 0 | 15 | 182073 |
| 1, 2 | 0 | 25 | 182083 |
| 1, 2 | 1 | 25 | 182615 |

The repeated read tests the same cell twice, so inconsistent answer paths cannot occur. They still occupy space. Moving the second offset from one to two adds five positions in each child, ten in all. Changing all leaf answers then adds 532 positions while the partial count stays fixed. This is why the read calculation yields a lower bound. [pcc:unverified]

**Reproduction.** Keep the [compiler study](../p61_compiler_20261215/REPORT.md) beside this one. With Lean 4.35.0, Git and GNU/Linux, run these commands in this directory. The first prepares the pinned public packages and Mathlib cache. No S3 access is needed. [pcc:unverified]

```sh
lake exe cache get
./replay.sh
```

The [script](replay.sh) checks local hashes and the upstream revision, builds the modules and compares the transitive axiom audit. The last step replays the local modules with Lean's kernel checker on one thread. The shorter `./replay.sh --build` stops after compilation. These checks never expand the giant tree. [pcc:unverified]

**Scope.** The result is independent of the execution-time analysis in [PR #8412](https://github.com/isogeny-labs/crypto/pull/8412). The read contribution cannot be added to a per-query transition count. No time measurement or lower bound on other counters follows. The earlier source and leaf diagrams retain their original units and remain unchanged. [pcc:unverified]
