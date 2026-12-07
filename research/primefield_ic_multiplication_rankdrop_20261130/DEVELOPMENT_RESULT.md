# Protocol 016 development diagnostics

Status: nonqualifying development evidence. The preferred EKS Spot route was
unavailable because this runtime has no `kubectl`, and the repository's generic
Iso Lab workflow has no arbitrary-Python payload mode. None of the rows below
is a qualified A/A panel result.

## Exact completed development cells

The two pre-refreeze `p=31,n=5` quotient cells used schema v1. They are retained
but made ineligible for qualification by the rational-factor-base schema-v2
refreeze.

| Arm | Quotient witnesses | Exact direct match | Quotient input terms | Quotient basis terms | Quotient max basis degree | Root evaluations | Remainder input terms | Remainder basis terms |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| fresh | 3 | yes | 53 | 15 | 3 | 372 | 61 | 11 |
| planted | 4 | yes | 53 | 19 | 4 | 651 | 62 | 14 |

Both 32-section multiplication-nullity controls passed. Both dense-random
quartic controls reduced to the unit ideal with zero recovered triples. The
independent verifier accepted the exact witnesses and rejected nine mutations
in each cell. The quotient lift used fewer input terms than the matched
remainder system, but more basis terms and exactly the same staged root scans.

## Retained failures

The first `p=31,n=5,fresh` wrapper attempt exited `127` because
`/usr/bin/time` was absent. The repaired wrapper did not use that executable.

The first pre-refreeze `p=31,n=10,fresh` call exited `1` with
`Failure: split factor base`. That exposed the false assumption that all ten
roots of unity had rational split curve fibers; only nine do. The source was
repaired and refrozen at commit `f790d1f1dd` before any replacement call.

The post-refreeze `p=31,n=10,fresh` call used the unchanged 900-second and
4-GiB bounds. It reached the timeout and exited `124`, with empty stdout and
stderr. The last observed process state before timeout was one CPU core and
633,980 KiB RSS. No candidate, witness, matrix, or decision JSON was emitted,
so there is nothing to verify or score as a mathematical miss.

The frozen development evidence therefore supports only this scoped finding:
the quotient presentation is exact on the completed `n=5` cells but did not
complete the first held-out `n=10` cell. The twelve-cell qualified decision
remains open; no replacement cell, fitted seed, speed claim, or complexity
claim is substituted.

## Next lead

The next separately frozen experiment will test a signed Mumford-pair lift.
For a monic quartic `q`, cubic `Y`, and curve polynomial `f`, it enforces
`q | x^n-1` and `q | Y^2-f` directly, then imposes the target divisor-class
condition through a sparse section equation. This preserves rational signs,
avoids norm squaring, and is compared against Protocols 006 and 016 plus a
support-matched random bilinear control. Mumford representation, Cantor
arithmetic, Prony/Hankel recovery, and sparse interpolation over roots of unity
are established prior art; the experiment tests only their narrow application
to this factor-base locator.

Sources checked for that boundary:

- Arnold--Giesbrecht--Roche, *Sparse interpolation over finite fields via
  low-order roots of unity*, <https://arxiv.org/abs/1401.4744>.
- Josz--Lasserre--Mourrain, *Sparse polynomial interpolation: sparse recovery,
  super resolution, or Prony?*, <https://arxiv.org/abs/1708.06187>.
- Iosevich--Mayeli, *Uncertainty Principles on Finite Abelian Groups,
  Restriction Theory, and Applications to Sparse Signal Recovery*,
  <https://arxiv.org/abs/2311.04331>.
- Lange, *Efficient Arithmetic on Genus 2 Hyperelliptic Curves over Finite
  Fields*, Theorem 2.2 on Mumford representation,
  <https://eprint.iacr.org/2002/121>.
- Diem, *On the discrete logarithm problem for prime-field elliptic curves*,
  <https://eprint.iacr.org/2017/609>, and Amadori et al., *A New Index
  Calculus Algorithm for the ECDLP*, <https://eprint.iacr.org/2017/1262>.
