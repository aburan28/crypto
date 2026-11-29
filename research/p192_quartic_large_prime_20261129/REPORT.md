# P-192 quartic double-large-prime result

## Result

The frozen run generated and verified 512 nontrivial partial divisor relations
on the retained smooth plane quartic.  It reached the target after 991 eligible
secant pairs: 512 residual quadratics split over `F_p` and 479 were
irreducible, for a measured split yield of 51.664984864%.

Every split line was checked as an actual principal divisor class with the
retained Khuri--Makdisi arithmetic.  The separate checker reconstructed all
991 restrictions with its GMP polynomial path, re-evaluated all maps, and
checked all 512 transported partial sums with OpenSSL `prime192v1` arithmetic.
It also replayed all 9,978 retained factor-base images, the local-chart and
infinity cases, and four public `B F=[6]` companions.  The earlier accepted
composition suite remains the source for the old-shift, repeated-support,
special Riemann--Roch and triple-pole representation cases.

The 512 accepted edges produced 1,024 distinct exact residual quartic points.
Consequently the graph consists of 512 disjoint two-vertex components, the
residual incidence matrix has rank 512 and left nullity zero, and there is no
residual-cancelling recombination.  No full factor-base row was produced, the
closed rank stayed 428, and scalar recovery was not reached.

This closes exactly the first 512 split PP relations in the precommitted
gap-major schedule.  It does not show that every large-prime construction
fails.  In particular, it does not test a much larger base, FP-rooted trees,
nonlinear sections, extension-place large primes or batch collision methods.

## Evidence table

| Quantity | Producer | Separate checker |
| --- | ---: | ---: |
| eligible pair restrictions | 991 | 991 |
| split PP relations | 512 | 512 |
| irreducible residuals | 479 | reconstructed in the attempt stream |
| actual KM class checks | 512 | bound to producer count; not claimed as a second KM implementation |
| transported P-192 partial sums | 512 | 512 OpenSSL checks |
| exact residual vertices | 1,024 | 1,024 |
| repeated vertex occurrences | 0 | 0 by reconstructed graph |
| residual rank / nullity | 512 / 0 | 512 / 0 |
| nonzero full rows | 0 | 0 |
| baseline / combined rank | 428 / 428 | 428 / 428 |
| graph/control checks | 8 | 6 corruptions rejected |
| retained point images | reused by producer | 9,978 independently re-evaluated |
| local / infinity old images | included in retained path | 1 / 1 |
| public composition companions | retained certificate | 4 |

The complete relation stream is
`evidence/run-20261129-v3/result.json` (777,223 bytes, SHA-256
`1666358534a6343343e8645355ed2d0f4f7dd216ba78e324442a65774a996719`).
The checker record is `evidence/run-20261129-v3/checker-result.json` (SHA-256
`a37e6d6c89b389e3d1b11a9ac97e4099759cfa03f7b258d08fd1804a620a7fe0`).
Both remain unsigned `[pcc:unverified]` evidence; `signed_independent_verdict`
is therefore false even though the separate arithmetic replay completed.

## Cost ledger

The accepted v3 call used one selected CPU with a 1 GiB worker limit.  All
four sequential wrapper stages exited zero.

| v3 stage | Wall s | User s | System s | Peak RSS KiB |
| --- | ---: | ---: | ---: | ---: |
| producer strict build | 21.166267494 | 19.303041 | 1.835993 | 467,420 |
| checker strict build | 6.897108194 | 6.495298 | 0.384779 | 329,144 |
| producer | 189.651711788 | 189.324740 | 0.073446 | 49,588 |
| checker | 5.657068475 | 5.597355 | 0.050667 | 44,852 |
| **accepted continuation** | **223.372155951** | **220.720434** | **2.344885** | **467,420 max** |

The producer's non-additive internal wall clocks were 0.425742 s for
input/map setup, 189.170413 s for collection plus 512 KM checks, 0.006053 s
for graph elimination/rank, and 0.002161 s for frozen controls.  The accepted
end-to-end continuation cost was 0.436273742 wall seconds per retained partial
relation; the producer portion was 0.370413500 seconds per relation.

The retained construction, transfer, accepted 9,978-point relation set and
complete fixed-line closure cost 2,139.284 seconds.  Charging that once gives
2,362.656155951 seconds through accepted v3.  The preserved v2 defect run
added 28.201040250 seconds (two successful strict builds plus a 0.431865717 s
failed producer).  Thus the measured retained + v2 + v3 development ledger is
2,390.857196201 seconds.  v1 stopped while copying a sparse-checkout-missing
protocol before the timed build stages; it performed no arithmetic and has no
worker-cost receipt.  Source development compiles outside the immutable
wrappers were not timed and are not included.

## Transfer and exceptional representations

The typed transfer remains

```
F = phi o pi^* : E[r] -> J(C)(F_p)
B = pi_* o phi^vee : J(C)(F_p) -> E(F_p)
B o F = [6] on E[r].
```

Since `r` is prime and `gcd(6,r)=1`, the restriction is injective and `B`
recovers the source subgroup up to the invertible scalar 6.  The retained
composition evidence exercises source/destination infinity, the old-shift
representation, local rational-map charts, repeated support, the special
Riemann--Roch dimension-two representation and the triple-pole case.  This
run adds a separate GMP/OpenSSL replay of every retained factor-base image,
one local-chart image, one infinity image and four public composition
companions, and then applies the same `B` formulas to both residual points of
all 512 new relations.

No partial row was counted as a target relation merely because its quartic
class vanished.  A row had to pass the destination subgroup and sum checks;
removal of residual images additionally required an exact residual-matrix
dependency.  The latter never occurred.

## Controls and interpretation

The producer accepted a duplicate-edge fixture, a cancelling even cycle and
an accepted vertical full row, and rejected the noncancelling odd positive
cycle.  The checker rejected mutations to a line coefficient, residual
coordinate, map image, edge coefficient, attempted-pair coverage and kernel
coefficient.  No fixture or mutation row entered the research matrix.

The zero nullity agrees with the predeclared uniform-endpoint collision model,
but the model is not used as a proof.  The only empirical conclusion is that
this 512-edge deterministic PP graph supplies no full row.  The next useful
experiment must change the residual universe: expand the factor base toward
the plane-curve scale and build an FP-rooted large-prime tree, or use a
precommitted nonlinear section family with enough intersection points to
increase base support and reduce residual support.  Repeating the completed
fixed-base secant family is not justified.

## Reproduction

From this directory, with the retained input tree present, run:

```sh
bash run.sh \
  ../p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json \
  evidence/replay-<new-id>
```

The destination must not exist.  The wrapper copies source and inputs, checks
the pinned archive and hashes, compiles both workers with strict C++17 flags,
runs them under the fixed limits, gates every expected count and hash, and
checks that archived bytes did not change.  Accepted v3 records source commit
`8280e495ced82fb471ddfce69ae088ae095e6e3e`; its source/input/binary manifests
and exit records are committed beside the outputs.

## Sources

- Claus Diem, *On the discrete logarithm problem for plane curves*, JTNB 24
  (2012), Sections 3.1--3.3, <https://doi.org/10.5802/jtnb.815>.
- Gaudry, Thériault and Thomé, *A double large prime variation for small genus
  hyperelliptic index calculus* (2004), Sections 2--3,
  <https://cacr.uwaterloo.ca/techreports/2004/corr2004-29.pdf>.
- Retained transfer and composition evidence in
  `../p192_quartic_transfer_scale_20261128/REPORT.md` and
  `../nist_cover_three_tests_20261116/composition_verification_20261126/`.
