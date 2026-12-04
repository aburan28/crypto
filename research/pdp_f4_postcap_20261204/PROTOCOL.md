# Frozen follow-up for the PDP F4 post-cap delay

Frozen 2026-12-04 before editing the stop path or running another cell. The first probe in `research/pdp_f4_progress_20261203/RESULTS.md` gave an exact p12289 `t=3` control and a `t=4` exit 124. Its last t4 event, 1.776 seconds after F4 progress began, was step 35 `reducer_start` with 610,264,311 planned dense entries, immediately before the 64,000,000-entry guard. No JSON or F4 completion report followed. [pcc:unverified]

## Fixed change and cells

Add opt-in events at F4 graceful stop, after stopped-basis conversion, after the oracle receives the F4 report, and after dataset snapshot formation. For a solver-censored report only, keep bounded stop counters and the stopped-step trace but omit the full basis serialization and `format!("{rep:#?}")` debug dump from the dataset artifact. Preserve the F4 equations, cap, deadline, row order, arithmetic, extraction, and exact fallback. The ordinary uncensored dataset artifact remains as before. [pcc:unverified]

Build the release example from the new committed source. Run exactly the two fresh p12289 cancellation cells in `research/pdp_f4_progress_20261203/run.sh`: balanced q-only projective `m=4`, order `uuqq`, `t=3` then `t=4`, 64M nonzero cap, 10-second cooperative F4 budget, one CPU, 4 GiB address space, 60-second process deadline. Preserve raw stdout/stderr, exits, walls, source and binary hashes. Do not reroll or increase the cap. [pcc:unverified]

The `t=3` cell must retain the prior exact signed witness, F4 operation count, shape and stop counters. If `t=4` returns JSON, independently replay any witness and report solver censoring separately from exact group truth. If it still times out, use the last event to locate the unobserved phase without inferring completion. In either case, no rank panel runs absent the original uncensored F4 qualifier, and no finite result establishes `p^{o(1)}`. [pcc:unverified]
