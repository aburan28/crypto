# A7 local continuation result

Date: 2026-11-29. Status: `INCOMPLETE` for exact joint `d=4`.
All statements are `[pcc:unverified]`.

## Certificate gate: PASS

The single authorized c=5 certificate replay used `OMP_NUM_THREADS=4`, a
14-GiB process-tree ceiling, and a 3,600-second wall. It finished in 866.541
seconds at 3.0054 GiB peak RSS. The sole child record reported:

```json
{"verified":true,"p":65537,"k":10,"D":5,"columns":21700,"rank":18569,"rank_claimed":18569,"steps":18568,"generator_weight":2,"one_in_V":0,"one_claimed":0,"closure_sweep":"done","sweep_rows":3163,"sweep_bad":0,"kind":"lower"}
```

- Child log SHA-256:
  `c3cbf3541fc8d87f5a6df3fdafdf5d6f5455ca995d67d80ac4c98e9dbe64a7b1`.
- Watchdog receipt SHA-256:
  `ab4958ea2dbbf999e35e2bed58645d14223abfd3b966c602aa43361a2c910ae0`.
- Checker source SHA-256:
  `5ec14e5016fa471143255d38acfa749cc01de25b78fdfe978749c35ebd918a76`.
- Checker binary used for attempt 2 SHA-256:
  `69b559b9cb5b1e0264707712780fe6d4975488dd69fdc9e2440e8897e3b920ee`.
- Certificate SHA-256:
  `c5746830cf82ac1c38ffa7a8416bead7cbb684d20f0be6be832e90c97c6fca7f`.

This passes the frozen gate in `ATTEMPT2_PROTOCOL.md`.

## Exact joint d=4: INCOMPLETE

The gated producer ran once with the full mode set forced by
`CHARDESIGN_DMIN=4` and `CHARDESIGN_EXACT_LIMIT=20686`. It reconstructed the
18,569-row closure basis, built all 18,569 Fourier rows across 20,686 joint
modes, and entered exact in-place RREF. It reached these retained frontiers:

```text
elim rank=500  col=500/20686  (329s)
elim rank=1000 col=1000/20686 (662s)
elim rank=1500 col=1500/20686 (992s)
```

The external wall then fired. The watchdog receipt is:

```json
{"status":"timeout","exit_code":-9,"wall_seconds":3600.337,"peak_rss_gib":5.9114,"killed_by":"wall_budget","memory_ceiling_gib":14.0,"wall_budget_seconds":3600.0}
```

- Raw child log SHA-256:
  `eb1e4c2284d18cb3db1d8380492671e73a812e96e302dd6b0c267c471418006f`.
- Watchdog receipt SHA-256:
  `5896ca9a8667d0e5de25546c5515c82c01534f2a3333d4bcf1b810d9b72df90e`.
- Probe source SHA-256:
  `13dabdd80679e794a159b8fbbdd3f3f896a6fd4f85b04f29a12bb3e90ac12be8`.
- Cargo lock SHA-256:
  `a4ee69e358a26e81a52bce53c40c59b30907a14b03f6c1f4e67ef9d8cc341045`.
- Release binary SHA-256:
  `080ca6c16a10183f5c68bf229bf9d72380016ed5eaf95e4c110397e41cb2ac1d`.

There is no terminal `method`, rank, or `separates_1` record, and the log has
no subset-shell marker. The result is therefore `INCOMPLETE`, not
`FINISHED_NO_SEPARATOR`, and it does not determine `delta_5`. No d=5 cell was
admitted. No retry was made.

The next discriminating action is the already frozen 10-hour exact joint d=4
cell on the admitted high-memory route, or a separately reviewed exact-linear-
algebra implementation that emits an independently checkable separator or
row-space certificate. The current producer's completed Boolean/rank would
still be producer-only until that result-certificate gap is closed.
