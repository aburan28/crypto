# A2 auxiliary-isogeny certificate progress

Status: checked bounded fixture; general producer integration remains partial.
All results are `[pcc:unverified]`.

## Requested scope and delivered evidence

| Requirement | Status | Artifact or exact gap |
|:--|:--|:--|
| Versioned certificate schema | implemented | `SCHEMA.json`, schema `pkm-aux-isogeny-certificate/v1` |
| Independent validator | implemented for bounded prime fields | `validate_certificate.py`; it imports no producer code |
| `E_aux` / `E_target`, kernel and coset | checked on fixture | exact point count, exact kernel order, coset separation and producer-row join |
| Every rational x-map and codomain | checked on fixture | recomputed from `E_aux,Q,R`; numerator/denominator and codomain equations compared |
| Terminal point and non-2-torsion | checked on fixture | full point reconstructed, not only terminal x |
| Poles and saturation convention | checked on fixture | every fibre path avoids every pole; nonzero `tau` excludes the cleared-equation pole |
| Complete distinct fibre | checked on fixture | auxiliary group enumeration and independent exhaustive backward field preimage agree |
| Target lifts, signs and column IDs | checked on fixture | every fibre x is classified; all rational lifts receive deterministic IDs |
| Relation reconstruction | checked on fixture | signed target-curve points re-add to the producer target x; x witnesses join to `.sol.json` |
| Exact msolve binding | checked on fixture | `.ms` and solution SHA-256 joins plus independent polynomial evaluation |
| General current producer certificate | partial | current export row omits the fields listed below |

## Fixture

`fixtures/p127_t2/` is a public toy produced by the unmodified
`pkm_tower_pilot` at cryptanalysis revision
`a250e07c6c4258adcc7766196469f93901e72402`. The auxiliary curve is
`y^2=x^3+x` over `F_127`, its group order is 128, the kernel generator has
exact order four, and the two degree-two Velu maps define a four-abscissa
fibre. The target curve is independently chosen by the producer. These are
bounded replay facts, not evidence for an asymptotic or end-to-end advantage.
`[pcc:unverified]`

The fixture command was:

```bash
target/release/examples/pkm_tower_pilot \
  --p 127 --kinds isogeny --aux-supersingular --m 2 \
  --controls tower --t-min 2 --max-t 2 --planted 1 --random 0 \
  --ladder-t none --export FIXTURE_DIR --export-only \
  --out FIXTURE_DIR/rows.jsonl
```

The committed `producer-row.json` is the one scientific export row; the
producer's trailing run summary is intentionally not part of the certificate.

## Replay

```bash
python3 research/decomposition_leads_a1_a10_20261128/a2_certificate/validate_certificate.py \
  research/decomposition_leads_a1_a10_20261128/a2_certificate/fixtures/p127_t2/certificate.json \
  --source-root /workspace/cryptanalysis --self-test --json
```

Without `--source-root`, mathematical, fixture and file-binding checks still
run; source revision/source/lock bindings are then reported neither passed nor
failed.

## Current producer audit

The current `pkm-system-export/v1` row carries field, target curve coefficients,
auxiliary curve coefficients/order, kernel generator, coset representative,
full abscissa fibre, target x, `.ms` identity and raw polynomial solution. It
does not expose:

1. per-step kernel points, `xi`, `tau`, rational-map numerator/denominator or
   codomain curves;
2. the full terminal point (only the terminal constraint is implicit in the
   equations), its non-2-torsion check, or a declared pole/saturation policy;
3. target-curve fibre lifts, signs, stable column identifiers or a signed
   target relation;
4. semantic variable layout for `.sol.json`; or
5. source revision/source hash/Cargo lock/toolchain/binary bindings in the
   export row (`source_commit` is emitted only by `--construct-only`).

The fixture validator reconstructs these omissions independently for a
degree-two bounded case. That does not establish them for mixed odd-degree
chains, larger fields, old sealed `.ms` files, or arbitrary producer changes.
The producer should eventually emit this certificate directly, followed by an
independent implementation that rebuilds it from the frozen public inputs.

This certificate intentionally has no target-subgroup kernel-intersection or
dual-map field: the auxiliary isogeny does not act on the target ECDLP group.
