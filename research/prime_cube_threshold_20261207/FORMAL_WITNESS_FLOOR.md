# A bound on one formal proof witness

This is a source-level audit observation about the fixed-m formal oracle in
[the preprint's source](https://github.com/kaarelkaarelson/fast-ecdlp), pinned
at commit `d1deb5abe008e981206ed58cbd83012b6afc3740`. It does not validate the
Lean development, give a finite-size running time, or bound what any algorithm
must do. Subsequently, the original fixed-m theorem module built using the
pinned Lean toolchain and downloaded Mathlib cache; its `Solution.lean` axiom
report lists only the three standard axioms. See the main report for the
receipt and limitations. Mathlib itself was not rebuilt or fresh-checked.

In `lean/ECDLP/L60_Exp3.lean`, `uni_exp_gen` uses witness `F.Zu n`, defined as
`F.Zof (ellOf n) n`, the sum of three natural-valued terms. One summand in its
`zP` term is `(3*K^8 + 50)*(floor(log2(K+2)) + 1)` with
`K = Kb K0u (ellOf n)`. The vendored definitions in `UniParams.lean` and
`EngineGroup.lean` have `K0u=48`, `Kb K0u 0=48`, and
`Kb K0u (d+1)=9*Kb K0u d^16`, so K≥48 for every n. Therefore this summand is
at least `(3*48^8+50)*6 = 507227047723308`.

In `L60_Main.lean`, the displayed `uniReq_expG` proof obtains the preceding
witness Z and supplies `V = 2^(16*Z+127)` as a sufficient auxiliary size bound.
Following that particular witness gives `log2(V) ≥ 8115632763573055` for every
input. The source anchors and integer arithmetic are checked by
`python3 formal_witness_floor.py`.

If one asks that this *chosen auxiliary bound itself* fit even the relaxed
budget `V < p^(1/6)`, and writes `L = Nat.size p`, then `p < 2^L` implies the
necessary condition `L > 6*8115632763573055`, or at least
**48,693,796,581,438,331 bits**. This generous budget is not the m=7
cube-root decomposition allowance: `p^(2/7)` leaves only `p^(1/21)` of
exponent margin before `p^(1/3)`, and the full construction has other costs.

The proof's particular engine cost certificate is even looser. In
`L104_Engine.lean`, the long-input engine is bounded by `c*(V+1)^4808`; the
branch wrapper in `L104_Eng.lean` supplies the positive coefficient
`c+38*T+4` with the same exponent. Even before accounting for outer machine and
pipeline costs, this displayed upper bound cannot itself be below the same
relaxed `p^(1/6)` comparison budget unless L is at least
**234,119,773,963,555,490,641 bits**. This follows from positivity of the
coefficient and `V+1 > V`; it says nothing about the engine's actual cost.

Although `engCost_longHF` states its coefficient existentially, tracing the
proof through `L104_Uni.lean` gives the explicit sufficient witness
`c = 200*(4*4096^200)^4 = 51200*2^9600`. For m=7, the branch wrapper's
corresponding coefficient is `C = c + 38*T1(6) + 4`, where T1 is given below;
exact integer arithmetic gives `floor(log2 C)=9615`. Including just this
coefficient raises the same relaxed necessary bit-length floor for the
displayed certificate to **234,119,773,963,555,548,331**. This traces one
particular proof witness; the source theorems package it existentially, and
other bounds or implementations may be much smaller. Further costs and
constants outside this engine certificate are still not accounted for. The
coefficient identity is kernel-checked in `coverage_constants.lean` using
the standard axiom `propext`; the source trace and final floor remain the
independent written and integer-arithmetic checks described here.

Using the actual m=7 exponent margin, the same necessary-condition arithmetic
is sharper. If an accounting argument requires this particular long-input
auxiliary bound `V` to be below `p^(1/21)`, then necessarily
`L ≥ 170,428,288,035,034,156`. If it instead requires the displayed engine
cost certificate, including its coefficient, to be below `p^(1/21)`, then
necessarily `L ≥ 819,419,208,872,444,419,156` bits. The verifier checks both
integers. These requirements are conditional on using those certificates in
that accounting, not requirements on the true runtime or all algorithms.
The latter number also lies below the range in which the supplied reduced-
input estimate guarantees the short lookup branch for all good queries;
the long-branch certificate cannot be treated as the cost of those queries.
In neither branch do these calculations establish a crossover.

## The finite short-input branch

The chosen formal command is also not a ready-to-run solver. For m=7 it
sets `r=6`, `Uc r=1544832*7`, and the branch threshold in `L92_Hr3.lean` is
`T1=max(18*7^2+3*7+1, 4*(1544832*7)^4)` =
**54,698,721,961,685,319,700,451,426,304 reduced-input bits**.
Below that threshold, `engBr` uses `lookCmd`: `dispatch` selects a decision
tree whose `7*ℓ` Boolean probes index answers defined by the noncomputable
`tabAns`. Fully expanding that abstract tree for a given length ℓ has
`2^(7ℓ)` leaves; its longest arm below the cutoff has depth `7*(T1-1)`.
This counts the displayed syntax tree, not a lower bound on compressed code,
nor the running time after a table has been supplied.

The reduced-input length for a good m=7 query is at most `6*L+22`, with
`L = Nat.size p`, by `L92_Count.lean`; consequently 256-bit examples fall in
the lookup branch. The claimed finite machine can contain an enormous fixed
table in its description; the theorem's fixed-m asymptotic existence and
step count do not price constructing or storing that table. We have not
materialized it and do not assume it is inherently incompressible.

More generally, the displayed `6*L+22` bound guarantees that **every good
m=7 query** takes this short-input branch whenever the prime's bit length is
at most **9,116,453,660,280,886,616,741,904,380**. This is the largest L
certified by that particular upper bound and the strict branch inequality;
it is not a claim about the exact branch boundary for all inputs, nor a
security or runtime lower bound. `formal_witness_floor.py` checks both sides
of the integer boundary against the pinned source anchors.

This number is merely a floor for this *particular sufficient bound* under a
deliberately permissive comparison. `V` is an upper-bound parameter, not a
measured runtime; a smaller valid parameter, a sharper cost proof, or a
different implementation may exist. The generic `EngCostF` asserts existential
constants `c,E`; the particular proof witnesses traced above make E and c
explicit at the engine layer. There are other machine,
network, relation-coverage and linear-algebra costs. Thus this observation
neither computes the finite-size crossover nor proves the machine is slow,
nor establishes a bound on elliptic-curve DLP in general. The separate
Anthropic-engine recurrence discussed elsewhere in this folder is not used
in this calculation.
