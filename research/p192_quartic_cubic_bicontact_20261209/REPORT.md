# P-192 quartic cubic-bicontact relation result

## Outcome

The frozen cubic run completed and replayed independently. It generated 1,757
admitted cubic-bicontact relations and 1,719 matched four-place-control
relations from 4,096 members per arm. Every admitted divisor passed an actual
Khuri--Makdisi zero check, its transported P-192 row passed in the producer,
and the separate checker reconstructed the geometry and verified the P-192 sum
with OpenSSL. The producer replay is byte-identical. [pcc:unverified]

The bicontact arm improved raw admission by 38 relations, or 0.927734375
percentage points (2.2106% relative), but it did not improve relation
connectivity. All 9,753 new residual places across both arms are private,
every measured nullity is zero and both coefficient-aware 2-cores are empty.
The bicontact arm is therefore not useful under the frozen stopping rule. This
is a measured negative dependency result, not a target solve or an ECDLP
advantage claim. [pcc:unverified]

## Exact source and inputs

- relation source revision:
  `03029e40e27eb3deda70e441fb6f55ff2ce62ae0`;
- census source revision:
  `5d9d2035931597f19f6c45a86a589f2c1383871e`;
- accepted construction SHA-256:
  `2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500`;
- plane-quartic model SHA-256:
  `38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540`;
- elliptic back-map SHA-256:
  `72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129`;
- deterministic domain: `p192-quartic-cubic-bicontact-v1`.

The run used Linux 6.18.64 x86-64, Debian GCC 14.2.0 and OpenSSL
3.5.7. Every scientific process was pinned to one CPU with a 1 GiB address
space limit and a 7,200-second per-process timeout. The workspace lacked GNU
`/usr/bin/time`; the unchanged runners were executed in an unprivileged mount
namespace that supplied the Debian `time_1.9-0.2_amd64.deb` binary. Its source
URL and hashes are retained in this evidence directory. The initial attempt
stopped before compilation when GNU Time was absent and is retained as a
zero-compute environment error.

## Census and transfer gate

The complete census processed all 225 degree-six fibers and found 115 distinct
degree-two places, well above the frozen `m >= 4` activation gate. Producer and
checker results include 225 factor-product checks, 230 conjugate map checks,
115 trace identities `Tr(B(Z))=[2]Q`, 340 P-192 subgroup checks and six
corruption controls. Census result and replay share SHA-256
`b0b987c6bbb95cf349ec5a8cbee399975499b7793cf09bf7ebb1209627589808`.
The checker result hash is
`34f8a4f2bec8d0c80709bec76c885b01e63d935655e6c188b4bc67c701790aab`.
[pcc:unverified]

The relation checker then independently replayed all 3,476 admitted quartic
relations and OpenSSL P-192 sums, 5,602 rational and 4,151 quadratic residual
map evaluations, all 9,978 retained map images, the retained local-chart and
infinity representations, and four public P-192 subgroup companion identities
`B(F(P))=[6]P`. Its output was reproduced byte-for-byte by the separately
built static checker. [pcc:unverified]

## Yield and independence

| arm | admitted / raw | yield | target rank / nullity | difference rank / nullity | combined rank / nullity | places private / total | 2-core edges |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cubic bicontact | 1,757 / 4,096 | 42.8955% | 1,757 / 0 | 1,642 / 0 | 2,185 / 0 | 4,935 / 4,935 | 0 |
| four-place control | 1,719 / 4,096 | 41.9678% | 1,719 / 0 | 1,604 / 0 | 2,147 / 0 | 4,818 / 4,818 | 0 |

The pooled matrix contains 3,904 rows (428 retained baseline rows plus all
3,476 new rows), has rank 3,904 and nullity zero. The complete result and
replay share SHA-256
`43f403d8f850a77cc1a95d2cf84b712efaa7a789999c1b9bf4338c6d3cf8f9bf`;
the independent checker hash is
`2d9158b9547e0c7aa67e868c8f448a3ee6321cdd216d1f2fdd239c0d49070c6a`.
[pcc:unverified]

All 8,192 raw members were classified. Neither arm had a rank drop, duplicate
parameter, singular member, chart failure, nonproper intersection, failed
contact multiplicity, nonunit residual recovery, nonsquarefree residual or
incidence failure. The remaining rejection counts are exactly the nonadmitted
factor patterns `1+3` and `4`.

## Cost ledger

| scope | wall seconds | notes |
| --- | ---: | --- |
| source strict/sanitizer qualification | 125.616858624 | 12 build/control stages, all exit 0 |
| static bundle builds and controls | 81.38 | six static binaries and five controls |
| census wrapper | 56.01 | builds, controls, producer, checker and replay |
| census scientific stages | 31.14 | 13.76 producer, 3.41 checker, 13.97 replay |
| relation wrapper | 3,362.82 | 11 recorded stages |
| relation scientific stages | 3,321.68 | 3.15 census check, 1,707.61 producer, 63.48 checker, 1,547.44 replay |
| off-worker static checkers | 61.14 | stable census match and byte-identical relation-checker output |
| **current full evidence** | **3,686.966858624** | all rows above without double-counting their subtotals |
| retained predecessor charge | 2,628.583335713 | charged once, as frozen |
| **current scientific + predecessor** | **5,981.403335713** | census and relation scientific stages plus predecessor |
| **full evidence + predecessor** | **6,315.550194337** | qualification, builds, all run stages, off-worker replay and predecessor |

Peak RSS was 141,916 KiB among relation scientific stages and 516,916 KiB
among current build stages. The raw cost JSON files are retained rather than
reconstructed from the table.

## Reproduction

With GNU Time installed, the source-closed local sequence is:

```bash
census_out=$(mktemp -u /tmp/p192-cubic-census.XXXXXX)
research/p192_quartic_fiber_degree2_20261130/run.sh \
  taskq/deploy/eks-karpenter/p192-tangent-relations/accepted-result.json5 \
  "$census_out"

relations_out=$(mktemp -u /tmp/p192-cubic-relations.XXXXXX)
research/p192_quartic_cubic_bicontact_20261209/run.sh \
  taskq/deploy/eks-karpenter/p192-tangent-relations/accepted-result.json5 \
  "$census_out/result.json" "$relations_out"
```

The durable GitHub/EKS workflow is
`.github/workflows/p192-cubic-bicontact-relations.yml`. It rebuilds the exact
static closure, binds source and image digests, admits budget/pool state,
launches one zero-retry job and runs the off-worker verifier. The local result
does not depend on the previously blocked AWS OIDC path.

Compressed `result.json` and `result-replay.json` for both phases, checker
outputs, stage records, costs, manifests, environment records and the
off-worker outputs are under `evidence/local-20261210-v1`. Decompression does
not change the raw hashes cited above.
