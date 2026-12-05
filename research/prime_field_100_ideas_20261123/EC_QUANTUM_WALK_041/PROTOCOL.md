# EC100 #41: coined quantum walk over exact signed EC relations

Frozen 2026-11-28 before the first compile or execution. The attachment proposes a quantum walk on a **prime-factor graph in Fp×**. For E(Fp), no prime-factor graph or point-smoothness map is given. This bounded adaptation uses the natural four-cube adjacency of the already verified 16 signed-point candidate masks in `EC_GROVER_040_PROTOCOL.md`. It executes the named coined-walk mechanism as a classical state-vector simulation, not a quantum circuit or device. `[pcc:unverified]`

## Input and exact coefficient map

Use `E/F1009: y²=x³+x+14`, target `Q=(0,425)`, and the two fixed triples of EC points `[(4,456),(10,32),(29,35)]`, `[(5,12),(10,32),(25,23)]`. Bit 3 chooses the triple; bits 0–2 choose point signs. The exact predicate is `sum_{j=0}^2 (-1)^bit_j P_j = Q`, checked by EC group arithmetic for all 16 masks. Prior independent GP control marks 5 and 14; require those exact marks as a positive control. A marked mask is a verified signed-point relation, with its sign coefficients known before testing. It is not a general factor-base relation generator or a target-log certificate. [pcc:unverified]

The graph is the four-dimensional hypercube. Its coined Hilbert space has 16 vertices × 4 directions. Start with real amplitude 1/8 on each of 64 basis states. At an unmarked vertex apply Grover diffusion `2 mean(a_x) − a_{x,d}` on the four coin amplitudes; at a marked vertex apply `−I`; then shift `(x,d)` to `(x xor 2^d,d)`. This is the Shenvi–Kempe–Whaley coin/shift construction with **two** marked vertices, for which this protocol claims no asymptotic theorem. Simulate exactly 0 through 12 steps; require norm 1 at every step. A second unmarked-oracle state must remain uniform. The primary frozen checkpoints are steps 2, 4 and 8; the full trajectory is descriptive.

Matched controls use the same 16-mask truth table: (1) classical simple random walk on the same four-cube, initialized uniformly and checked at the initial vertex and after each move, with marked paths absorbed; (2) uniform sampling without replacement with `t+1` membership queries; (3) the closed-form Grover probability with `t` logical phase-oracle calls plus final verification, as in the prior #40 panel. Report oracle counts separately: one marked-coin oracle per quantum-walk step, one final measured-candidate EC verification, 16 initial truth-table EC evaluations, and 16 EC predicate branch evaluations per step in the **classical simulator**. Each predicate evaluates three EC additions, so simulator call count is `48(t+1)`. These branch counts are not reversible circuit gates. Record internal setup and total cold nanoseconds; do not infer hardware throughput or an ECDLP speedup from the 16-state model. [pcc:unverified]

The falsifier for this fixed adaptation is the exact step trajectory: a failure of EC truth-table, unitary norm, independent rational replay, or control alignment invalidates the run; weak success at the frozen steps argues against this graph/coin choice, without ruling out other walk constructions. The original method would additionally require a scalable EC candidate graph, coherent update and marked oracle, fault-tolerant gate counts, target-rank certificate, and cold same-target rho comparison.

Literature/KB reviewed before construction: [Shenvi, Kempe, Whaley, *A Quantum Random Walk Search Algorithm*](https://arxiv.org/pdf/quant-ph/0210064) gives the hypercube shift and the Grover/`−I` marked coin for a single marked vertex; [Hein and Tanner, *Quantum search algorithms on the hypercube*](https://arxiv.org/abs/0906.3094) analyzes related symmetry-reduced walks. The shared KB contains primary quantum-walk search passages and no EC signed-point walk construction in the first targeted searches; its revision is `0ebe094eb6054cb8ae9da01c6a8f25c4` (refreshed 2026-11-25). No novelty claim is made.

## Frozen source, execution and replay

Native Rust source `walk.rs` SHA-256 `4a5aaa2f7c3f84c8a281108557c3227beb8c977db8a1057fd33618e376b6d970`. Independent PARI/GP source `VERIFY.gp` SHA-256 `8aa0a264444d7cd5aad4897b829ae7f2985b8114d4e8f6ee3ab62812358c08ce`; it recomputes the EC truth table and all 13 walk probabilities as exact rational numbers, plus the classical random-walk control. Use explicit Rust 1.99.1 compiler, compile `walk.rs` to a local binary outside this directory, and run under a 60-second cap. Capture compile stdout/stderr/exit, run stdout/stderr/exit, GP stdout/stderr/exit separately. GP requires an explicit completion sentinel and empty stderr because parser errors can return shell exit zero. Preserve any failure and use a separately frozen V2 source/receipt for repair.

Run `scripts/checkpoint.sh gate` first and preserve its exact result. The user's earlier explicit local-only checkpoint bypass applies if this isolated checkout still lacks `.resume/RESUME.md`; no cloud spend, private key or third-party target is involved. No PCC ledger claim is minted by this fixed signed-mask experiment.

## Admission amendment before first compile

The gate returned shell exit 2 with `missing .resume/RESUME.md`, recorded in `checkpoint.*.txt`. This fixed, public, local experiment proceeds under the user's earlier explicit local-only bypass. Source hashes, curve, candidate set, walk coin/shift, step cap and controls remain as frozen above.

## V2 compiler-edition repair, before retry

The first Rust compile exited 1 and the producer never started. Standalone `rustc` defaulted to an older edition, in which array `.into_iter()` yields references; the three type errors are preserved verbatim in `compile.stderr.txt`, with `run.exit.txt=not_started`. Retry the **identical frozen source hash** once with explicit `--edition 2021` and the same `-O` flag, writing distinct `compile_v2.*` and `run_v2.*`. No mathematical input or control changes. Any additional error requires a new frozen amendment.

## Exact result and limits

The V2 compile and run both exited 0 with empty stderr. Rust stdout SHA-256 is `08b740962a766d757493190645fb8cd3021a45cb8767661757db760e47c9428b`. All 16 points/predicates were checked; exactly masks 5 and 14 were marked. State norm remained 1 at steps 0–12, and the unmarked-oracle state remained uniform. Independent GP exited 0 with empty stderr and the explicit completion sentinel; its stdout SHA-256 is `632d00036f25d2758a2bfa80815d2b9e99ce079dbd0d0368c6fc57aa61094f09`. It reconstructed the same EC marks and exact rational probabilities for all 13 steps. `[pcc:unverified]`

| Fixed checkpoint | Coined-walk marked probability | Classical checked walk | Uniform without replacement | Grover, same logical oracle count |
|---:|---:|---:|---:|---:|
| 2 | `1/2` | `11/32` | `0.350000000000` | `0.945312500000` |
| 4 | `13/32` | `127/256` | `0.541666666667` | `0.012207031250` |
| 8 | `403/2048` | `22943/32768` | `0.825000000000` | `0.019456863403` |

At step 2 the walk is above both local classical controls but below Grover on the same marked predicate. By steps 4 and 8 it is below both classical controls. A descriptive step-9 peak is `6013/8192` against checked-walk `193093/262144`; it was not a frozen selection rule. Oscillation and two marks prevent extrapolating a hitting-time law from this panel. At step 12 the simulator has made 624 EC addition calls across initial truth-table construction and per-vertex oracle branches; it reports 12 logical marked-coin oracle applications plus one final verification. Cold setup was 1,500 ns and the full 13-step simulation and controls took 233,417 ns in one unisolated run. Those wall values measure a classical simulator and cannot price a coherent EC predicate circuit. `[pcc:unverified]`

The named walk mechanism was executed on a precisely defined EC relation graph, but that graph is a sign-mask hypercube, not the attachment's unspecified prime-factor graph. The output is a verified relation-mask distribution, not an ECDLP target-column solve. A scalable candidate graph and reversible EC oracle with gate/depth/readout cost are still necessary for an algorithmic claim. No new PCC ledger ID was minted. [pcc:unverified]

Publication amendment: three `[pcc:unverified]` prose tags were added after measurement to make the existing claim boundary explicit for the repository lint. The frozen source, inputs, raw output and verifier hashes did not change.
