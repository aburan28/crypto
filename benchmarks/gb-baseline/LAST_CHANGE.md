## Gröbner baseline re-benchmark

Counts: 6 **cost unit changed**, 5 **still error**, 5 **unchanged**

| curve | m | status | counted cost new/base | wall new/base | verdict |
|:--|--:|:--|--:|--:|:--|
| M31 | 2 | ok | 1.000 | 0.99 | unchanged |
| M31 | 3 | ok | 1.000 | 0.53 | unchanged |
| M31 | 4 | ok | 1.000 | 1.23 | unchanged |
| M31 | 5 | error | — | — | still error |
| M31 | 6 | error | — | — | still error |
| M31 | 7 | error | — | — | still error |
| M31 | 8 | error | — | — | still error |
| M31 | 9 | error | — | — | still error |
| N31 | 2 | ok | 1.000 | 1.06 | unchanged |
| N31 | 3 | ok | 1.000 | 1.29 | unchanged |
| N31 | 4 | ok | — | 0.85 | cost unit changed |
| N31 | 5 | ok | — | 0.67 | cost unit changed |
| N31 | 6 | ok | — | 1.00 | cost unit changed |
| N31 | 7 | ok | — | 0.87 | cost unit changed |
| N31 | 8 | ok | — | 0.91 | cost unit changed |
| N31 | 9 | ok | — | 1.18 | cost unit changed |

_Counted cost is the harness's own unit and decides faster/slower (tolerance 1%); wall time is descriptive (shared runner). Stage diagnostics only, `[pcc:unverified]`._
