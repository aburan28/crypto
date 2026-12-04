## Gröbner baseline re-benchmark

Counts: 6 **cost unit changed**, 5 **still error**, 5 **unchanged**

| curve | m | status | counted cost new/base | wall new/base | verdict |
|:--|--:|:--|--:|--:|:--|
| M31 | 2 | ok | 1.000 | 1.25 | unchanged |
| M31 | 3 | ok | 1.000 | 1.56 | unchanged |
| M31 | 4 | ok | 1.000 | 1.62 | unchanged |
| M31 | 5 | error | — | — | still error |
| M31 | 6 | error | — | — | still error |
| M31 | 7 | error | — | — | still error |
| M31 | 8 | error | — | — | still error |
| M31 | 9 | error | — | — | still error |
| N31 | 2 | ok | 1.000 | 1.32 | unchanged |
| N31 | 3 | ok | 1.000 | 1.66 | unchanged |
| N31 | 4 | ok | — | 1.12 | cost unit changed |
| N31 | 5 | ok | — | 1.00 | cost unit changed |
| N31 | 6 | ok | — | 1.24 | cost unit changed |
| N31 | 7 | ok | — | 1.13 | cost unit changed |
| N31 | 8 | ok | — | 1.03 | cost unit changed |
| N31 | 9 | ok | — | 0.88 | cost unit changed |

_Counted cost is the harness's own unit and decides faster/slower (tolerance 1%); wall time is descriptive (shared runner). Stage diagnostics only, `[pcc:unverified]`._
