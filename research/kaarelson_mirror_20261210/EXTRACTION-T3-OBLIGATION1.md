# T3 obligation 1 — computable engine extraction: sketch and native prototype

Status: **prototype landed, sketch complete; the obligation's full chain
(Lean TM2 step function -> measured steps -> 2^o(L)) is partially discharged.**
No pcc claim; every number [pcc:unverified][SCRATCH-UNCERTIFIED].

## 1. What the engine is (the mapping target)

The Kaarelson engine (Lean-stated, Lean-noncomputable) decomposes a target on
E(F_p) via a counting network. The reference implementation
(`upstream_fast_ecdlp/scripts/network/netlib.py` + `check_network.py`) makes
the evaluation computable:

- `Spec(p, a, b, m, R, prefix, par)` builds the variables V and gadgets G:
  |G| = 6m - 4 (2m point gadgets sq/curve + 4(m-1) chain gadgets inv/slope/
  xsum/ysum), |V| = 12m - 10.
- `Sim.accept(vals)` = prefix_ok -> chain_accept (per chained variable) ->
  `gadget_accept(g, vals)` for every g in G; each gadget_accept is a full
  gate-level run FA -> MID -> IB -> CAR (digits -> DFT messages -> bilinear/
  linear combination -> inverse DFT -> carry check).
- `topology(sp)` enumerates the network units: FA nodes (per variable,
  min(A1, nd_v)), MID (|G|*A2), IB (|G|*A1), CAR (|G|*T), CH (per chained
  variable, nd_v) — `len(nodes)` is the mirror's "gates held" (iteration 14).

**The mapping:** one accept runs |G| gadget evaluations, each performing the
FA/MID/IB/CAR work the topology enumerates; so `len(nodes)` is the evaluation
work per accept up to a bounded constant (one gate unit = one topology node).
The Lean TM2 step function charges a bounded number of TM2 steps per gate
unit; the extraction makes `len(nodes)` computable natively, which is the
measurable quantity the bound C_k * 2^{L/k} constrains.

## 2. Native prototype (landed)

`node_count.rs` reproduces `len(topology(sp).nodes)` from (L, m, D) without
running the reference arithmetic:

- p = 2^L - 3 (the mirror's build prime); B = least b with b^m >= p;
  ell = bit_length(B-1) — computed as ceil(L/m), validated below;
- d = cdiv(L+2, D); T = 2D; lg = log2(T); A1 = 2^cdiv(lg,2); A2 = T/A1;
- |G| = 6m - 4; nd_v = cdiv(bits_v, d);
- len(nodes) = sum_v min(A1, nd_v) + |G|*(A2 + A1 + T) + sum_chained nd_v.

**Cross-check (`crosscheck_nodes.py`):** the checker binds the public upstream
repository `https://github.com/kaarelkaarelson/fast-ecdlp` at commit
`d1deb5abe008e981206ed58cbd83012b6afc3740`, verifies SHA-256 for
`check_network.py`, `netlib.py`, and `brute_force.py`, compiles the native
counter into a temporary directory, and compares 76 (L, m, D) cells at the mirror
sizes (L in {64, 256, 1024, 4096, 16384}, m in {2, 3}, D in {2..256}) —
**0 mismatches** against the reference `len(nodes)`, and ell = ceil(L/m)
holds at every cell. The native counter also reproduces the mirror's
iteration-14 gates-held values: 184 (the g=16 cell, m=2 D=4) and 3168
(g=768 at L=16384, m=2 D=128).

Reproduction after checking out that commit:

```sh
FAST_ECDLP_ROOT=/path/to/fast-ecdlp python3 crosscheck_nodes.py
```

## 3. Measurement at mirror sizes (`node_count_mirror_sizes.txt`)

| m | D | node counts L=64..16384 |
|---|---|---|
| 2 | 2 | 100, 100, 100, 100, 100 (flat) |
| 2 | 4 | 184, 184, 184, 184, 184 (flat) |
| 2 | 16 | 528, 544, 544, 544, 544 |
| 2 | 64 | 1600, 1700, 1746, 1760, 1760 |
| 2 | 128 | —, 2958, 3098, 3154, 3168 |
| 2 | 256 | —, 5568, 5954, 6134, 6194 |
| 3 | 4 | 333, 333, 333, 333, 333 (flat) |
| 3 | 256 | —, 9953, 10724, 11084, 11204 |

Growth is flat or mild (m=2, D=256: +11% over a 64x range of L); the growth
enters only through nd_v = cdiv(bits_v, d) at small L and saturates. Against
the Lean-stated C_k * 2^{L/k}: every envelope holds trivially (node counts
are astronomically below 2^{L/k} for k >= 1) — the 2^{o(L)} shape is
confirmed natively, consistent with iteration 14's mirror result.

## 4. What is discharged and what remains (T3 obligation 1)

**Discharged:** the network evaluation step count (len(nodes)) is now
computable natively and measured at the mirror sizes; the 2^{o(L)} growth is
confirmed without the Python reference in the measurement path.

**Remaining (named):**

1. **TM2 steps per node constant.** The Lean machine charges a bounded number
   of TM2 steps per gate unit; the exact constant per node type (FA/MID/IB/
   CAR/CH) is not yet pinned from the Lean statement. The extraction gives
   len(nodes); the bound comparison needs the per-node TM2 charge.
2. **The full decomposition search — DISCHARGED (accounting).** The
   lexLeast search is the prefix walk: `lexLeast_eq_iter` runs the walk
   `m*(L+1)+1` steps, one oracle call each; `drvBound m L T` charges the
   whole driver (the `(m*(L+1)+2)*(2*T+31)` term is the walk length times
   the per-call cost), so the search factor is polynomial in L and already
   inside the iteration-33 TM2 bound. The IC-level call count (relation
   collection, `Nd = 2*(f+s)/c` per round) is the iteration-34 call
   structure: `tm2_call_structure.rs` measures `log2(Nd(m*)) ~ 2*sqrt(L*log
   L) = o(L)` at the optimal growing m — also charged, also subexponential.
3. **Lean conditional theorem.** A Lean statement linking len(nodes) x
   (TM2 charge per node) x (search factor) to the 2^o(L) bound, with the
   heuristics as explicit hypotheses — the T3 item 5 formalization.
4. **The full engine pipeline** (relation collection + decomposition + linear
   algebra) for the end-to-end T3 claim — beyond obligation 1.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; native prototype checked
against the reference (76 cells, 0 mismatches); toy/development tier; single
host.
