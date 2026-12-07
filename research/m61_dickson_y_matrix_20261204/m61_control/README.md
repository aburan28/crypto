# Selected M61 supplied-section control

This standalone Rust control exercises the y-chart algebra on the selected
public E40 field, `p=2^61-1`, with Dickson degree `B=4096`. Its fixed
torus seed, four leaves, target, section and expected quartic were
preregistered in the parent [protocol](../PROTOCOL.md) before the native
run. The source was committed at `e110cfab8bbb274492e8b055089e1af43f611881`
before the frozen run. It is a **supplied-section** control: the four
leaves and section parameters are embedded in the program, so it
does not find them from target coordinates or time a search.

Reproduce on a host with Rust:

```sh
rustc -O -D warnings --test research/m61_dickson_y_matrix_20261204/m61_control/control.rs -o /tmp/m61_y_bridge_tests
/tmp/m61_y_bridge_tests
rustc -O -D warnings research/m61_dickson_y_matrix_20261204/m61_control/control.rs -o /tmp/m61_y_bridge_control
/tmp/m61_y_bridge_control
```

The [frozen raw receipt](evidence/frozen_control/manifest.json) binds
the exact source and executable hashes, Rust version, commands,
process exits, wall/CPU/RSS diagnostics, and [stdout](evidence/frozen_control/control.stdout).
The two small-field unit tests passed. The selected-field run passed
all of these exact checks:

- fixed norm-one torus generator has order `2^61`; its selected
  `z` has order `4B=16384`;
- all 4096 traces are distinct roots of `D_4096`; exactly 2031
  have rational E40 lifts, none with `y=0`;
- the four fixed canonical leaves lie on E40, sum to the fixed target,
  and satisfy the normalized section through `-R`;
- a determinant of multiplication by the section in the cubic
  `x` quotient gives the fixed monic `H(y)`, equal to the product
  of the four known `y` roots;
- `D_4096(y²-40)=0` and `y^p-y=0` in `Fp[y]/H`; the compact
  inverse `D_10923(y²-40)` recovers each fixed `x`;
- subresultant point recovery, the bilinear `T` and quartic `G`
  guards, multiplication-by-`X` characteristic polynomial, and
  nonzero `x` discriminant agree.

| Phase | Fp additions | Fp multiplications | Fp inversions | Group-add calls |
| --- | ---: | ---: | ---: | ---: |
| Root/base construction | 69,919 | 695,963 | 1 | 0 |
| Fixed section and group-sum replay | 63 | 428 | 3 | 4 |
| Sample `[N]` validation | 1,026 | 18,848 | 150 | 154 |
| Given-section matrix/recovery | 5,539 | 5,703 | 4 | 0 |
| Total process arithmetic | 76,547 | 720,942 | 158 | 158 |

These counters include every multiplication performed inside field
exponentiation and inversion; they do not break exponentiation out as a
separate phase. Field negation implemented as `p-a`, integer comparisons,
sorting and allocation are outside the Fp addition/multiplication counters
but remain inside the process wall diagnostic.
The `[N]` checks verify two sample points against the previously
established group order `N=2305843009662956113`; they do not
independently certify that group order. The process wall and RSS are
local correctness diagnostics, outside EKS admission and any
matched-rho comparison. No parameter search, coordinate miss,
relation yield, rank, target descent or complete ECDLP is measured.
