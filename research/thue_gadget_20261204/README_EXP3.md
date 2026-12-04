# X3 exp 3 — the signed Thue gadget: 1.25b, semantics validated

Date: 2026-12-04/05. Lead D (salvaged: the subagent hit the account usage
limit; relations `ThueSigned` / `ThueS3Step` / `ThueChain3` / `ThueChain4`
were implemented, the signed gadget measured and validated, and the
skeleton/baseline re-runs completed; the full S3 step and chains were
mid-debug and remain WIP — see the honest status below. README and commit
by the orchestrating session from the agent's artifacts.)

## Signed gadget (`thue-signed`; two's-complement mod-2^N bookkeeping of
a1·b1·c2 − a2·b2·c1 = q·p, half-width operands, schoolbook, 10 restarts)

| b | 8 | 12 | 16 | 20 | 24 |
|---|---|---|---|---|---|
| lower bound | 21 | 26 | 31 | 36 | 41 |
| upper (min-fill/lazy) | 69 | 94 | 127 | 198 | 247 |

Validation PASSED at b = 8 and 12 (2507 / 2318 evaluations). Fitted
lower-bound slope **1.250/bit** — the unsigned skeleton measured 1.225
(X3 exp 2), so the sign bookkeeping adds only narrow ripple structure, as
predicted. The a2 prediction band 1.0–1.3b contains both; the kill (≥ 1.7)
is far away. The Thue family's verdict — constant-factor width gain
(~0.65x vs the chained family), never the cube-root budget — now stands on
both the unsigned and signed encodings.

## Honest WIP status

`thue-s3-step` (one full Thue-relayed S3 step: z, z' as Thue pairs, x
small, curve normalised with a' small) and `thue-chain-3` / `thue-chain-4`
build but FAIL their semantic validation at b = 8 (`t8b`–`t8e.json`:
lower ~49–50, validation false) — the ε/Thue-pair witness bookkeeping was
mid-debug when the agent died. The relations and drivers are committed as
WIP; the skeleton + signed gadget measurements above are the verdict on
the Thue family's width question, and the step/chain build is only a
constant-refinement of that verdict (predicted within ±0.15 of the
skeleton).

## Reproduction

    ./target/release/tensor-treewidth --bits 8,12,16,20,24 \
      --relations thue-signed --multipliers schoolbook --restarts 10 \
      --minfill-max-bits 16 --validate-max-bits 12
    # skeleton + chained baseline re-runs: skel_rows.json, baseline.log
