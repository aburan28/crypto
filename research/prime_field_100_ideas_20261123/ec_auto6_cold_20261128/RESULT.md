# Item 6: independent cold finite-automorphism control

`[pcc:unverified]` Local public-curve component result, 2026-11-28. See the
pre-execution [protocol](PROTOCOL.md), frozen [V2 GP source](PRODUCER_V2.gp),
[V2 stdout](PRODUCER_V2.stdout.txt), [stderr](PRODUCER_V2.stderr.txt), and
[exit](PRODUCER_V2.exit.txt). The [independent scalar replay](QUALIFIER.gp)
has its own [stdout](QUALIFIER.stdout.txt), [stderr](QUALIFIER.stderr.txt),
and [exit](QUALIFIER.exit.txt). Both admitted invocations exited `0`, had
empty stderr, and printed completion sentinels. The first output and the V1
timing-boundary defect remain preserved in the same directory.

The frozen first-eligible-curve rule selected `E/F_2017:y²=x³+3`,
`#E=2073=3·691`, subgroup order `r=691`, `G=(716,1546)`,
`ζ=294`, and `φ(G)=[437]G`. The target was the fifth orbit representative
`R=(1885,1828)=[5]G`, excluded up to sign from the 12-point base.
Knowing `[5]G` is used only to anchor the independent replay; this is a
relation-enumeration control rather than an unknown-log recovery experiment.

| V2 measure | Identical-base enumeration | Order-three quotient |
|---|---:|---:|
| Ordered signed candidates / representative patterns | 13,824 | 4,608 |
| Point additions for candidate sums | 27,648 | 9,216 |
| Target comparisons | 13,824 | 13,824 |
| Extra orbit checks | 0 | 3,456 |
| Exact signed witnesses | 48 | 48, identical 13,824-bit mask |
| Full rank, 13 columns over `F_691` | 8 | 8 |
| Projected rank, 5 columns over `F_691` | 4 | 4 |
| Complete cold common setup CPU / wall ms | 9 / 9 | 9 / 9 |
| Extra orbit setup CPU / wall ms | 0 | 5 / 5 |
| Collection CPU / wall ms | 22 / 22 | 21 / 21 |
| Derived cold setup plus collection CPU / wall ms | 31 / 31 | 35 / 35 |

The quotient preserves every relation but does not reduce target comparisons.
On this instance its 3x reduction in candidate-sum additions did not overcome
orbit setup: derived cold cost was 4 ms greater in each clock. Millisecond GP
timings from one deterministic run are diagnostic, not a stable speed ratio.
The post-collection point certificates checked both arms; the independent
qualifier used scalar congruences and reproduced 48 witnesses, exact mask
agreement, full rank 8, and projected rank 4. Full `PGL₂(F_p)` is not an EC
point-group action, so the original nonabelian quotient remains unsupported.

The first GP invocation emitted [stdout](ATTEMPT1.stdout.txt) and empty
[stderr](ATTEMPT1.stderr.txt), then its shell wrapper failed while assigning
zsh's read-only `status`; GP's exit was not recorded. The second identical
producer invocation supplied the exit receipt but exposed an asymmetric
collection timer. V2 changes only that timing boundary. All three outputs
are retained, with V1 timing excluded from the comparison. The checkpoint
gate exited `2` for missing `.resume/RESUME.md`; the user's local-only bypass
was used and no S3 checkpoint is claimed.

Selected SHA-256 receipts: V2 source
`1d8fc143d553be734455f159d20e155b0602603a1e24a492396a3966881d88c2`,
V2 stdout `818b4a2d992c7288803962e99ad1028614e291e5474683679f5e8057933b229e`,
qualifier source `e7189911746d428c31b89e0b6106ec5a7c1b0c15a56f2c1ac9bcdf2988e553bc`,
qualifier stdout `97bade0e77f9d2e70b767d3588695c4845eb04c56a32536b745b6b43bb1c3be9`.
