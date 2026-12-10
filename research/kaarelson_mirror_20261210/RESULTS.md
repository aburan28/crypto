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
