# Iteration 14 — counting-network step-growth mirror measurement

**Date:** 2026-12-10, this host. **Method:** import the reference network
implementation (`upstream_fast_ecdlp/scripts/network/check_network.py`,
`__main__`-guarded so the import is side-effect-free) and, per (L, m=2, g),
call its `best_for(L, m, g)` - which chooses the digit count D minimising the
cluster size P - recording `gates` (the number of gates the network holds at
that scale: the network-size proxy for decomposition steps, one gate = one
gadget contraction), `P`, `D`. Sweep L = 64, 256, 1024, 4096, 16384 at g = 16
(literal) and g = 768 (engine-scale proxy). Raw: `mirror_network_growth.json`.

## Measured growth

| g | L | gates held | P | D |
|---:|---:|---:|---:|---:|
| 16 | 64 | 100 | 2006 | 2 |
| 16 | 256 | 184 | 7075 | 4 |
| 16 | 1024 | 184 | 26275 | 4 |
| 16 | 4096 | 184 | 103075 | 4 |
| 16 | 16384 | 184 | 410275 | 4 |
| 768 | 64 | 100 | 909 | 2 |
| 768 | 256 | 898 | 1848 | 32 |
| 768 | 1024 | 912 | 5432 | 32 |
| 768 | 4096 | 3154 | 14448 | 128 |
| 768 | 16384 | 3168 | 43120 | 128 |

Gate count is flat in L for g=16 above L=256 and grows slowly for g=768
(log-log slope ~0.6 over the range); cluster size P grows ~linearly in L
(P/L ~ 31 -> 25 for g=16; ~14 -> 2.6 for g=768).

## Envelope check against the Lean-stated bound C_k * 2^{L/k}

Minimal C_k over the measured rows (log-space; `math.exp2`):

| g | k=1 | k=2 | k=4 | k=8 | k=16 |
|---:|---:|---:|---:|---:|---:|
| 16 | ~0 | ~0 | ~0 | ~0 | ~0 |
| 768 | ~0 | 0.0 | 0.0015 | 0.39 | 6.25 |

Every envelope holds with small constants at every k >= 1 - the network-size
growth is far below 2^{L/k} even for k=1 - i.e. gates(L) = 2^{o(L)} and
total bit-work g*P(L) ~ g * poly(L) is likewise subexponential in L. This is
**consistent with** the p^{o(1)} decomposition time of the Lean-stated
theorem at every measured scale; it does not prove it (the bound is per-k
with existential C_k, and the measured quantity is a network-size proxy, not
TM2 step counts).

## Caveats

- `gates` is the reference implementation's held-gate count at the chosen D,
  a proxy for steps, not the TM2 step function of the Lean machine.
- L <= 16384 only; fixed g (the engine-scale g = 3K^8 with K >= 2 is heavier
  than the topology sweep; g=768 is the proxy the reference's own growth
  block uses).
- The D chosen per (L, g) is the reference's minimiser of P, not of gates;
  a gates-minimising D choice could trade gates for P differently.
- All numbers [pcc:unverified]; development tier; no pcc ids; no benchrec
  record.

## Iteration 15 addendum — gates-minimising-D sweep (iteration-14 caveat closed)

`gates_min_sweep.py` evaluates every admissible D in (2, 4, ..., 256) for each
(L, g) of the iteration-14 sweep and records both the P-minimising D (the
reference's `best_for` choice) and the gates-minimising D. Raw:
`gates_min_sweep.json`.

**Result: the gates-minimising D is D = 2 at every (L, g), and the gate count
at D = 2 is constant 100 across the whole L range** (L = 64..16384, g = 16 and
768 alike). The P-minimising choice trades gates for P: at g = 768 it pays
898 -> 3168 gates (growing) for P = 1848 -> 43120, while D = 2 keeps 100
gates at P = 3309 -> 204909 (linear in L, ~12.5x larger than the P-minimum at
L = 16384).

**Iteration-14 caveat closed:** the gate *growth* observed there was an
artifact of the P-minimising D selection. Under gates-minimisation the
network-size proxy is flat in L (100 gates at every scale), so the envelope
conclusion (2^{o(L)} growth, all C_k envelopes hold) holds a fortiori — with
the genuine trade-off being gates vs cluster size P, not gate growth. Caveat:
"gates" remains the reference's held-gate count at the chosen D, a
network-size proxy, not TM2 steps.

All numbers [pcc:unverified]; development tier; single host.

## Iteration 32 addendum — T3 obligation 1: native engine-extraction prototype

`EXTRACTION-T3-OBLIGATION1.md` (this directory) sketches and partially
discharges T3 obligation 1 (computable engine extraction). Landed:

- `node_count.rs` — native (Rust) reproduction of `len(topology(sp).nodes)`
  (the mirror's "gates held") from (L, m, D), without the reference
  arithmetic: |G| = 6m-4, |V| = 12m-10, nd_v = cdiv(bits_v, d),
  len(nodes) = sum_v min(A1, nd_v) + |G|*(A2+A1+T) + sum_chained nd_v, with
  ell = ceil(L/m) (validated).
- `crosscheck_nodes.py` — source-bound to public upstream commit
  `d1deb5abe008e981206ed58cbd83012b6afc3740`, with SHA-256 checks on all
  three imported reference files. It compiles the Rust counter into a
  temporary directory and compares 76 (L, m, D) cells at the mirror sizes
  (L = 64..16384, m in {2,3}, D in {2..256}): **0 mismatches** against the
  reference len(nodes); ell = ceil(L/m) holds at every cell. This replaces
  the first checker revision's unreproducible machine-local absolute path.
  The counter reproduces the iteration-14 gates-held values (184 at the g=16
  cell; 3168 at g=768/L=16384).
- `node_count_mirror_sizes.txt` — the native measurement: node counts flat
  or mild in L (m=2, D=256: 5568 -> 6194 over a 64x range of L, +11%); all
  C_k*2^{L/k} envelopes hold trivially; the 2^{o(L)} shape is confirmed
  natively.

**Discharged:** the evaluation step count is computable natively and measured
at mirror sizes; 2^{o(L)} confirmed without the Python reference in the
measurement path.

**Remaining (named in the sketch):** (1) the TM2-steps-per-node constant
from the Lean statement; (2) the full decomposition search factor (len(nodes)
is per accept; the M-bounded lexLeast search adds a factor covered by the
Lean `subexponentialRate` statement); (3) the Lean conditional theorem
linking len(nodes) x per-node charge x search factor to 2^o(L) (T3 item 5);
(4) the full engine pipeline for the end-to-end T3 claim.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; native prototype checked
against the reference (76 cells, 0 mismatches); toy/development tier; single
host.

## Iteration 34 addendum — the engine-route call structure (H2 restated)

`tm2_call_structure.rs` + `tm2_call_structure.txt`: the engine route's call
structure, restated from the v2 Lean statements and measured natively.

- **Call structure:** `Nd = 2*(f+s)/c` draws per round (cap_bound,
  L116_Chernoff.lean:201; L119_WAlg.lean:7 plants while fewer than f rows
  are collected; round-failure budget round_failure_leW, L119_WMain.lean).
  f ~ X = floor(p^{1/m}) the relation-lattice target (coverage side
  conditions: f >= X/2 >= 6m w.p. >= 1-4/X, sufficient L >= m*log2(12m+1));
  1/c_m(1) = 8*16^m*c_E the Theorem-3 coverage constant.
- **Coverage check:** log2(1/c_m(1)) at m = 2..4096, the rigorous bound
  m*log2(m)+6m+log2(m)+6 holds at every value (0 failures); the two
  check_cm.py reference values reproduce (1/c_2 = 155648, 1/c_3 = 87818240,
  rel err ~1e-16).
- **Measured call count:** minimising log2(Nd) ~ L/m + log2(1/c_m) over
  admissible m gives m* ~ sqrt(L/log L) — m* = 3, 6, 11, 20, 38, 73, 141 at
  L = 64, 256, 1024, 4096, 16384, 65536, 262144 — and log2(Nd(m*)) =
  48.7, 95.2, 187.2, 386.9, 808.3, 1686.8, 3512.9, with the ratio
  log2(Nd)/L decreasing 0.761 -> 0.013: **the engine route's call count is
  2^{o(L)}** (shape ~ 2*sqrt(L*log L)). With the per-call engine cost
  C_k*2^{L/k} (Theorem 2(ii), LEAN, no hypotheses) the Tier-B total is
  2^{o(L)} — subexponential (T3 route).
- **Fixed-m reading (paper-derived):** log2(Nd(m=5)) - L/2 < 0 for L >= 256
  (consistent with the paper's m >= 5 rho-beating claim); the exact f
  instantiation and the paper's p^{2/m+o(1)} constant are paper-derived
  (flagged; the loop anchor is cap_bound with f = X/2, s = f).

H2 restated in `research/prime_ic_parallel_20261209/T3-SUBEXPONENTIAL.md`
(§3 H2, §4 F2, §5 obligation 3): the yield criterion is the acceptance rate
at the chosen m vs c_m (factor-2 band); the acceptance-rate TEST needs the
computable engine (H1 gap). The EXTRACTION doc's search-factor item is
discharged: the lexLeast walk (m*(L+1)+1 calls) is charged by drvBound, and
the IC-level call count Nd is measured here.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; toy/development tier;
single host; log-space arithmetic (the (2m-1)!! sum is O(m), exact for
m <= 8).
## Iteration 35 addendum — native engine evaluation, increment 1 (H1 gap)

`engine_witness.rs` + `crosscheck_engine.py` + `engine_witness_crosscheck.txt`:
the first native (Rust) increment of the computable engine — the witness
integer-identity path (netlib.py path (a): Spec.witness + Gad.value; the
reference's exhaustive tests prove it equivalent to the gate-level path (b),
whose work the iteration-32 topology count measures).

- **Ported:** the witness computation (u_i = x_i^2, qc/q0-q3 quotients with
  Python floor-division semantics, modinv chord slopes, range check) and the
  gadget integer-polynomial evaluation (|G| = 6m-4: sq/curve per point,
  inv/slope/xsum/ysum per chain), with an operation counter.
- **Cross-check:** 25/25 tuples identical vs the reference on exhaustive
  small-p tuples (p=7 m=2: no x<B points; p=13 m=2,3), including the
  all_zero=true valid-decomposition case ((0,4)+(3,6)=(9,3) over F_13,
  found by group-law scan). The planted-R configs are off-curve (all_zero
  false everywhere); the VALID pass exercises the acceptance path.
- **Measurement (kappa anchor, integer-identity level):** per accept at m=2:
  56 muls + 36 adds (gadget evaluations) + 32 witness ops. This is the
  integer-identity work per accept; the gate-level path (DFT, FA/MID/IB/CAR)
  adds the topology-counted work (iteration 32: len(nodes)).

**Remaining (increment 2, named):** the full gate-level Sim port (Par digits,
DFT constants, fa_msg/mid_out/IB/carry, accept) — the engine's actual
evaluation path — which turns the topology node count into a measured
source-step count and pins the kappa anchor end-to-end.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; toy/development tier;
single host; integer arithmetic (i128, exact at the tested sizes).

## Iteration 36 addendum — native engine evaluation, increment 2 (gate-level Sim path)

`engine_sim.rs` + `crosscheck_sim.py` + `engine_sim_crosscheck.txt`: the
gate-level Sim port (netlib.py path (b): FA -> MID -> IB -> CAR per gadget),
the engine's actual evaluation path.

- **Ported** (Rust): the Par layer (d, D, T, A1, A2, h, M, mod = 2^M+1, om
  table, Tinv, signed) at small sizes where mod fits u32 (p=7,13: choose_par
  D=2, M=12, mod=4097 — verified: choose_par picks D=2 for L=3,4); digits,
  dft_const, fa_msg, mid_out, ib_out, carry_ok, gadget_accept; the witness
  computation (iteration-35 logic) and the signed gadget builder, so the
  binary is self-contained.
- **Par invariants verified**: A1*A2 = T, h*A1 = D, om(0) = 1, om(T/2) = -1
  (2D-th root of unity), at both small sizes.
- **Cross-check: 64/64 gadget evaluations identical** vs the reference
  Sim.gadget_accept on the same witnesses (exhaustive small-p tuples,
  including the all_zero=true valid decomposition and the off-curve planted-R
  rejections), with the FA/MID/IB/CAR op accounting reproduced by the Python
  side (formula == execution count).
- **Measurement (kappa anchor, gate-level path):** per gadget_accept at D=2:
  FA=15, MID=29, IB=8, CAR=4, total 56 ops (averaged over the 64 gadget
  evaluations; 48 accepts). Per-node reading: IB_ops/IB_nodes = A2, and the
  MID/FA ops per node are formulas in (A1, A2, |bil|, |lin|, |vars|) — the
  topology node count (iteration 32) x the per-node op formulas is the
  measured source-step count per accept, pinning kappa end-to-end.

**Remaining (named):** the mirror-size Sim run (L up to 16384 needs bignum
arithmetic mod 2^M+1 for M up to 256 — the small-size port validates the
structure; the mirror sizes need a bignum layer), and the full accept
(prefix_ok + chains + all gadgets) end-to-end timing.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; toy/development tier;
single host; u64/i128 arithmetic (mod 4097 exact at the tested sizes).

## Iteration 37 addendum — native engine evaluation, increment 3 (full accept)

`engine_sim.rs` (extended) + `crosscheck_sim.py` (extended) +
`engine_sim_accept_crosscheck.txt`: the full accept port (netlib.py
Sim.accept: prefix_ok + chains + all gadget_accepts), completing the native
engine at the small sizes.

- **Ported** (Rust): chain_accept (the val < bound digit-arithmetic range
  check), chains_of (the chained variables and their bounds: x_i < B-1,
  y_i/w_k/lam_k/sx_k/sy_k < p-1), and accept_full (prefix_ok trivial for the
  empty prefix + chains + all gadget_accepts, short-circuit). Plus the
  group-law point_add/tuple_sum for the VALIDACCEPT true-path case.
- **Cross-check: identical** — 8 planted-R ACCEPT lines (all false, the
  off-curve R rejects at xsum1; op totals 388 match the Rust short-circuit
  accounting) + 1 VALIDACCEPT line (true: the valid decomposition
  [(0,4),(3,6)] = (9,3) over F_13 accepted end-to-end).
- **H1 gap closed at the small sizes:** the computable engine now runs
  end-to-end natively (witness identities, iteration 35; gate-level Sim,
  iteration 36; full accept, iteration 37), all cross-checked against the
  reference.

**Remaining (named):** the mirror-size Sim run (L up to 16384 needs bignum
arithmetic mod 2^M+1 for M up to 256 — the small-size port validates the
structure) and the full-accept end-to-end timing at the mirror sizes.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; toy/development tier;
single host; u64/i128 arithmetic (mod 4097 exact at the tested sizes).

## Iteration 38 addendum — bignum field layer mod 2^M+1 (mirror-size foundation)

`bignum_field.rs` + `crosscheck_bignum.py` + `bignum_testvectors.txt`: the
bignum field arithmetic mod 2^M+1 — the foundation for the mirror-size
gate-level Sim port (the small-size port, iteration 36, used u64 at mod
4097; the mirror sizes need M in {72, 80, 96, 288, 1056}, up to 17 u64
limbs, from the reference choose_par at L = 64..16384).

- **Implemented** (Rust, little-endian u64 limbs): add (carry sum + one
  conditional subtraction of mod), mul (schoolbook 2N-limb product + the
  Fermat-style fold 2^M == -1 (mod 2^M+1): P = lo + hi*2^M == lo - hi, both
  cases < mod), neg/sub, pow (square-and-multiply), digit decomposition
  digits(v, d, n) for witness/constant-scale values, hex I/O. The fold is
  valid for any M (no primality needed; the reference's mod is composite at
  the mirror sizes, e.g. 2^72+1, and the arithmetic is identical).
- **Cross-check: 722/722 test vectors, 0 mismatches** vs Python
  arbitrary-precision arithmetic at all five mirror parameter sets:
  ADD/MUL/SUB/NEG/POW 100 each (random elements, frozen seed 20261210),
  OM table 212 (om[e] = 2^{wexp*e} mod M), DFT 5 (dft_const on the
  gadget-scale constants konst = -b + O*p, O = 2^{L+1}, up to ~2^{32768} at
  L=16384), DIGITS 5 (witness-scale decomposition).
- **Bug found and fixed during the cross-check:** the fold sign was initially
  hi - lo; the correct fold is lo - hi (2^M == -1), caught by the first
  M=72 MUL/POW mismatches and fixed before the clean run.

**Next (iteration 39, named):** the gate-level Sim port on this layer at the
mirror sizes (FA/MID/IB/CAR/gadget_accept/accept with bignum field ops),
cross-checked against the reference on witness values dumped at mirror sizes
— the measured accept cost at the mirror sizes (the kappa anchor end-to-end)
and the enabler for the obligation-3 acceptance-rate test vs c_m.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; toy/development tier;
single host.

## Iteration 39 addendum — gate-level Sim at the mirror sizes (bignum field)

`engine_sim_big.rs` + `witness_dump.py` + `witness_dump.txt`: the gate-level
Sim path (netlib.py Sim: FA -> MID -> IB -> CAR per gadget) ported to the
iteration-38 bignum field layer mod 2^M+1, cross-checked against the
reference at the mirror sizes.

- **Ported** (Rust): fa_msg, mid_out (Xh + C + Zp), ib_out, gadget_accept,
  the om table (om[e] = 2^{wexp*e} mod M, indexed mod T — the reference's
  `om(e) = _om[e % T]`), dft_const on the bignum gadget constants, and the
  carry chain. The carry_ok runs in i128 (valid for M < 126: the L=64/256/
  1024 mirror sizes have M = 72/80/96); the bignum signed carry_ok for the
  larger sizes (M = 288/1056) is the next increment.
- **Witness dump** (Python, reference side): prime34(L) (random prime p == 3
  mod 4, fast sqrt), random curve coefficients, m points with x < B and
  distinct x, group-law sum S with the partial-sum distinct-x check, Spec +
  witness + sim.accept; dumps CONFIG / GADGET (konst, bil, lin cnum) / VAR /
  ACCEPT blocks, plus bit-flip perturbation cases (reject path). Frozen seed
  20261210.
- **Cross-check: 54/54 cases, 0 mismatches** at L = 64 (M=72), 256 (M=80),
  1024 (M=96), m in {2,3}: 18 true decompositions accepted + 36 perturbation
  cases rejected. The native gate-level path matches the reference on both
  the accept and the reject path at three mirror sizes.
- **Bug found and fixed during the cross-check:** fa_msg and mid_out indexed
  the om table without `% T` (the reference does `_om[e % T]`); caught by the
  L=256 index-out-of-bounds panic and fixed.

**Remaining (iteration 40, named):** the bignum signed carry_ok for the larger
mirror sizes (M = 288 at L=4096, M = 1056 at L=16384 — the i128 path is valid
only for M < 126), and the native witness computation mod p (bignum mul/inverse
/division) — the enabler for the obligation-3 acceptance-rate test vs c_m.

All numbers [pcc:unverified][SCRATCH-UNCERTIFIED]; toy/development tier;
single host; bignum field mod 2^M+1 (iteration 38 layer), i128 carry chain.
