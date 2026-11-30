# Requirement and evidence matrix

| Requirement | Evidence now | Pass rule | Current state |
|---|---|---|---|
| Exact source identity | `EC1N163Csect163k1h38cbcc381b09`; SEC 2 parameters in `BinaryCurve::sect163k1` | equation, field, generator and subgroup order match | satisfied by repository registry |
| Distinct endpoint identity | equation with `a6=0x7b5754...72c4`; mapped generator emitted by predecessor producer | exact coefficient and both generator coordinates are fixture-bound | producer implemented; fixture unrun |
| Explicit map and dual | predecessor forward/dual evidence SHA-256 `d0b204...37523` | both signed compositions equal `[45641]` | observed, independently unverified |
| Subgroup preservation | mapped generator killed by prime order; degree coprime to order | source and image generator checks pass | predecessor observed; fixture recheck unrun |
| Wrong-model control | endpoint generator rejected on `a6=1` model | must reject | implemented; unrun |
| Generic arithmetic control | same Lopez--Dahab implementation on source and endpoint | all outputs on named curve; field-op ledgers retained | implemented; unrun |
| Identity-isomorphism null | identity copy of source arm | output equals source A for every scalar | implemented; unrun |
| A/A noise control | independent labels `source-ld-a` and `source-ld-b` | exact output/count equality; timing range retained | implemented; timing unrun |
| Koblitz-specific source baseline | arbitrary-width tau-NAF over the 163-point squaring orbit | output equals source LD for every scalar | implemented; unrun |
| Paired inputs | frozen `scalar-panel.json` | same materialized scalar for every arm | frozen |
| Complete transfer cost | construction + forward map + destination + dual/recovery + verify | every phase separately counted and timed | open; no complete-cost result |
| Statistical evidence | seven interleaved rounds plus A/A and paired confidence intervals | frozen gates in `PROTOCOL.md` | unrun |
| Security assertion | separate coordinate-input unknown-scalar evaluator and matched reference | not part of this study | no claim |
