# Round72 coordinate extraction and CM transport

Diagnostic exact-count result, outside the admitted IC/rho table.
[Study and source](../../research/p192_round72_extractor_20261130/README.md),
[full results](../../research/p192_round72_extractor_20261130/RESULTS.md),
[PDF](RESULTS.pdf), [native validation](../../research/p192_round72_extractor_20261130/qualification/AUDIT.json).

450 standard finite cases, 876 zero-denominator controls, 398 cases in each CM
arm; 24 historical P192 witnesses rejected as zero-denominator, nine synthetic
prefix targets recovered, three actual targets have no hit in indices 0..26.
Complete CM transport preserves all 398 solver ledgers and adds 1,590 field
multiplications. No timing advantage, matched-rho comparison or full-P192
extraction is claimed. Xeon8573C/CPU0, partial host visibility, no L2.

The copied plot shows native exact counters over all 199 F211 targets per
layout. [Plot source](../../research/p192_round72_extractor_20261130/plot_results.py).
Whole-command resource times in the report include controls and reference work.
