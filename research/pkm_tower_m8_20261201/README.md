# PKM/Kummer tower at N = 21: feasibility on a 48 GiB Mac (2026-12-01/02)

**Kind.** local feasibility probe and document review; no deciding run. **Card.**
`backlog/XP-20261201-pkm-tower-m8`. **Full report.** [`REPORT.md`](REPORT.md) (344 lines).

## Verdict

**No-go on this machine.** The deciding step is the degree-8 F4 round. The only recorded attempt at
this cell (msolve 0.6.5, `-t 16`) selected 398,409 degree-8 pairs and died at
`VmHWM_kB = 104,410,572` = **99.6 GiB** before the round reported anything; the native
`f4_fp_tower` projection is **133–146 GB**. This host has 48 GiB — 2.1× short of the measured
figure, 2.8–3× short of the native one. A deciding run needs **≥128 GiB** (256 GiB recommended;
≥192 GiB for one native process, 384 GiB for two, per the frozen protocol).

## Measured control and probes

- **N = 15 sanity control** (msolve 0.11.0, `-t 8 -v 2`): exit 0, **332.74 s**, 3.79 GiB peak, 25
  rounds, `D = 7`. It matches the committed 0.6.5 control's degree, verdict and largest matrix
  (100,807 × 82,416); 23 of 25 round lines are identical.
- **N = 21, 600 s cap**: exit 124, 7.04 GiB peak, two degree-7 rounds, `D = 7`, no degree 8.
- **N = 21, 1,200 s cap**: three degree-7 rounds (the third took 541.5 s), ~7.10 GiB, then SIGTERM
  from the harness. At the measured 4.6–6.7× speed factor, reaching degree 8 takes ~1.5–2 h here and
  then needs ~100 GB.

## Correction to the record

Item-03's "three productive degree-8 rounds within 5 GB" is the **m = 4, N = 20** cell, not
m = 3, N = 21; it does not transfer. The smallest informative cell is N = 21 itself: N = 18
fits (13.6 GB) but is already `D = 7`, so re-running it adds nothing.

## Files

`REPORT.md`; `scratch/` holds the N = 21 system, the N = 5/7 logs and the watch script. Nothing in
the repository was modified by the probe.
