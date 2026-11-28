# Frozen GP parser repair for item 52 independent check

Frozen 2026-11-28 after the original producer and V1 GP run, before invoking V2. Producer compile/run exited 0 with empty stderr and `RUN_OK=1`. The V1 GP process exited 0 but stderr contained six syntax errors; its printed zero-state count was not computed and is **rejected**. The original `verify.gp`, `verify.stdout`, `verify.stderr`, and `verify.exit` remain unchanged. V1 stdout SHA-256 `3077c1ee2087301d1d1775f82b04565606847a1095ad5311ddf7dda84c0317ca`; stderr SHA-256 `edaccb5f34ec7b017c54a0e652ac9c6acdf2e4db5cfe5948f53dbb74700817cd`; exit file records `0`. `[pcc:unverified]`

The sole V2 change is the GP loop parser: put the nested loop and its statement block on one physical line. The fixed curve, EC source equations, normalized kernel, energy formula, enumeration domain and expected acceptance checks are unchanged. `verify_v2.gp` SHA-256 `fcb0f93a05508132d5b2156e0f1f46c0acecab575ef4aa7114d00579ee3f0227`. Run once from repo root as `gp -q research/prime_field_100_ideas_20261123/EC_ISING_KERNEL_052/verify_v2.gp`, capturing `verify_v2.stdout`, `verify_v2.stderr`, `verify_v2.exit`. Require process exit zero, empty stderr, both completion lines, exactly one zero state and finite smallest positive energy; preserve any new failure. No producer rerun or input change. `[pcc:unverified]`

## V2 result

The one V2 invocation exited zero with empty stderr. It printed `EC_VERIFY_OK` for group order 11, source rows and normalized kernel `[9,5,1]`, and `QUBO_VERIFY_OK` for 3,872 valid states, exactly one zero state and least positive energy 1. The rejected V1 output remains recorded separately. `[pcc:unverified]`
