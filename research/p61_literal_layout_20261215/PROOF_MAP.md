# Layout proof plan for PR #8414

**Instance.** Use the exact flat instruction count `Factoring.Aux.SProg.size` and the finite labels `ECDLP.L77.ΛR` of the recoded program. Apply the published constructor at arity seven. No runtime or curve laws are required. The compiler sources are pinned by [the parent](../p61_compiler_20261215/PROOF_MAP.md). The [previous inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) covers CryptoLean. The shared knowledge base executable was unavailable. [pcc:unverified]

| Order and component | Existing object or law | New obligation |
|---|---|---|
| 1. Read contribution | PLib.Cmd, compile, Lay.cell, Sim.simLoad and SProg.size | Retain only fixed read offsets under sequence and both conditional branches. Prove this charge fits the static layout after compilation. |
| 2. Final levels | ECDLP.L92.dtree, seg, probesL and Cmd.shift | Split the last two probes of the last tree. Count both children in syntax, for arbitrary answers. |
| 3. Entire program | cntTop, ccCmd, wrapFn and CostBridge.whole | Follow the subterm through the guard and the wrappers. Use the previous obligations at the pinned threshold. |
| 4. Width | ECDLP.L77.ΛR and Fintype.card_le_of_injective | Apply cardinalities to a fixed-width label encoding. Keep the large powers symbolic. |
| 5. Controls | Small literal probe trees and published compiler | Compare the contribution, direct counts and compiled size. Audit the dependency closure and replay the local modules. |

**Fidelity.** Both alternatives of a conditional occupy positions in this flat instruction layout. Counting them is appropriate only for description size. None of the arguments assumes the program visits those positions. Neither elapsed time nor the size of a compressed equivalent follows. [pcc:unverified]

## What the checked statements cover

The [program containment proof](Placement.lean) follows the published definitions from the top command to the last tree in the shifted dispatcher. The gate command and its flag remain universally quantified. This includes the published choice at arity seven without invoking any specification of that gate. The [endpoint](Width.lean) refers to exactly the [recoder label type](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/ECDLP/L77_Rec.lean#L41-L46) for the wrapped program. The absent control label after halting is outside this type. [pcc:unverified]

The [controls](Examples.lean) keep the original tree constructor. The raised local limits there allow kernel reduction of the four finite terms. The proof at the actual threshold instead uses structural inequalities and exact small powers. No theorem computes the full tree. [pcc:unverified]
