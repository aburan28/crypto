# T3 obligation 1 — topology-count diagnostic and extraction boundary

Status: **the reference topology count is reproducible, but it is not a Lean
TM2 step count and does not partially discharge computable engine extraction.**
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

**Reference-level mapping only:** one accept runs |G| gadget evaluations, each performing the
FA/MID/IB/CAR work the topology enumerates; so `len(nodes)` is the evaluation
topology size per accept. The checked Lean sources do **not** identify one
topology node with a bounded number of TM2 steps. The v2 proof instead bounds
the source command's `srcCost` and then applies a generic cubic source-to-TM2
simulation. Consequently `len(nodes)` is a separate diagnostic, not the
quantity constrained by the TM2 theorem.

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
are astronomically below 2^{L/k} for k >= 1) on these 76 finite cells. This
is finite consistency of the topology proxy, not confirmation of a
subexponential asymptotic or of TM2 runtime.

## 4. What is discharged and what remains (T3 obligation 1)

**Discharged:** only the reference implementation's topology count is now
computable natively and reproduced on 76 source-bound cells.

**Primary-source correction.** At upstream commit
`d1deb5abe008e981206ed58cbd83012b6afc3740`:

Source bindings (SHA-256): `L109_CountChallenge.lean`
`6a8e6a018fd57387ad50c7b596907afbda64b9b877db4b79edf83730c19ea2e6`,
`L109_Source.lean`
`b02592574ca1fff90151013e1f43a81952919f34877daeadaf735bb0dfc5e350`,
`L132_Final.lean`
`b48518053639b3d81dc880726ff98ed0ff0afd11e81c35e5f36aa84fab38f098`,
and `L61_Main.lean`
`64083213cde9bc4b81d1a5b08b1540fca94ad8843f7a0a5f9e6d18632eccfd29`.

1. `ECDLP.L132.countingRate_all` proves the source theorem
   `∀ m, ECDLP109.countingRate m`. The definition of `countingRate` explicitly
   quantifies over **every fixed `m`** and then supplies a machine and constants
   for that `m`. [pcc:unverified]
2. For `m >= 2`, the proof route is `cntTop _ 10 (ccCmd r 1400)` with source
   cost `Tg(L) + 21L + T(L) + 8` (`L132_Final`), followed by the explicit
   generic simulation time
   `cc * (Q * ((2L+1)+k0+S(L)+1)^2 + (2L+1)+1)^3 + 1`
   (`L109_Source`). It contains no `len(nodes)` term.
3. The older `L61_Main.driver_subexp` theorem is conditional on a `ZSpec` and
   a source-oracle cost function `T`. It also contains no theorem identifying
   `T(L)` with `kappa * len(nodes)`. Iteration 33's table is therefore a
   conditional sensitivity calculation under that extra hypothesis, not a
   measurement of the actual TM2 machine.
4. The older `L70_Capstone` route assumes `H_tau` and `H_link`; it does not
   supply a nodewise constant either.

**Uniformity boundary exposed by iteration 34.** The arithmetic model for the
draw count can choose a growing `m = m(L)` and obtain an `o(L)` expression for
that component under its stated coverage assumptions. The Lean theorem is
nonuniform in `m`: the machine, `Q`, `k0`, `cc`, and `C_k` may all depend on
the fixed `m`. Substituting `m(L)` into the fixed-`m` theorem does not yield one
uniform TM2 machine or a uniform `2^{o(L)}` bound. Bounds on those dependencies,
or a new uniform theorem taking `m` as input, are required before multiplying
the call-count model by the per-call theorem.

```mermaid
flowchart LR
  A["fixed m"] --> B["ccCmd / cntTop source cost"]
  B --> C["cubic source-to-TM2 simulation"]
  C --> D["fixed-m exact-count bound"]
  E["growing m(L) call-count model"] --> F["missing uniform bounds in m"]
  F -. "not yet composable" .-> D
  G["reference topology count"] -. "no proved cost map" .-> B
```

**Remaining:** extract and execute the actual v2 source command and its
`srcCost`/TM2 construction on bounded inputs, with the Lean correspondence
preserved; prove a uniform-in-`m` cost theorem if the growing-arity route is
used; and connect relation collection, exact counting/decomposition, linear
algebra, descent, success probability, and verification in one charged bound.
The topology counter discharges none of those obligations. [pcc:unverified]

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; native prototype checked
against the reference (76 cells, 0 mismatches); toy/development tier; single
host.
