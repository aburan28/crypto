# Quadratic-contact capacity and cost boundary

The frozen schedule contains two arms of 4,096 raw conic members. Every member
performs one `4 x 6` constraint check and, if proper, one degree-eight
elimination and degree-four factor classification. Only the three admitted
degree-1/2 patterns proceed to KM and map replay.

The preregistration baseline for a random squarefree quartic is `5/12` admitted
patterns, or about 1,707 members per arm. This is a calibration value, not a
prediction for the actual pencils. The run records every observed class.

At a conservative 2 KiB per retained relation record, both arms require less
than 16 MiB before JSON overhead. Sparse rows, dependency witnesses, place
keys, stage receipts, and source copies are capped by a 1 GiB per-process
virtual-memory limit. Each producer/checker/replay process has a 7,200-second
timeout. A timeout is a retained failed result, never a zero-cost row.

The complete cost is

```text
retained transfer/base path
+ complete-fiber census and replay
+ producer/checker builds and controls
+ both 4,096-member arms, including rejected candidates
+ all KM/map/subgroup/elimination work
+ independent checker
+ deterministic producer replay
+ failed attempts and admission/readback overhead.
```

No extrapolated cloud cost, censored timeout, or blocked OIDC launch is entered
as successful scientific work.

