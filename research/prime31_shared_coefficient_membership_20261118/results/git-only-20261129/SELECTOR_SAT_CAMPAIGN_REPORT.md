# Prime31 weighted selector-SAT campaign closeout

Frozen campaign outcome on 2026-11-29: **not advanced**. Every planned SAT
backend hit its preregistered B4 stop rule. No B6, B8, B12, B16, or B31 row is
authorized. The evidence is Git-only, `registered=false`,
`checkpoint_s3_admitted=false`, and `[pcc:unverified]`.

## Frozen controls

The isolated B4 grader completed in 0.16 seconds and 2,192 KiB RSS. It found
0 positive and 64 negative natural targets, generated eight planted controls,
and used 4,096 ordered four-slot words per half. Candidate data consumption
was false. The selected candidate rows used planted-00 and the lowest labelled
negative, natural-00. Every solver row reports all forbidden counters zero.

## Selected B4 rows

| Backend | Case | Rendering | Result | Seconds | Peak KiB | Variables | Clauses | XOR rows |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| native priority | planted-00 | CNF | timeout unknown | 900.07 | 367,020 | 860,856 | 2,991,530 | 0 |
| native priority | natural-00 | CNF | timeout unknown | 900.03 | 368,380 | 860,323 | 2,989,618 | 0 |
| native priority | planted-00 | CNF-XOR | OOM unknown | 41.76 | 11,006,432 | 860,856 | 1,355,646 | 408,971 |
| CryptoMiniSat | planted-00 | CNF-XOR | timeout unknown | 900.14 | 1,467,244 | 860,856 | 1,355,646 | 408,971 |
| CryptoMiniSat | natural-00 | CNF-XOR | timeout unknown | 900.08 | 1,498,736 | 860,323 | 1,354,986 | 408,658 |
| CryptoMiniSat | planted-00 | CNF | timeout unknown | 900.15 | 1,515,908 | 860,856 | 2,991,530 | 0 |
| CryptoMiniSat | natural-00 | CNF | timeout unknown | 900.12 | 1,407,456 | 860,323 | 2,989,618 | 0 |
| CaDiCaL | planted-00 | CNF | timeout unknown | 900.07 | 1,148,396 | 860,856 | 2,991,530 | 0 |
| CaDiCaL | natural-00 | CNF | timeout unknown | 900.07 | 1,157,728 | 860,323 | 2,989,618 | 0 |

There were eight timeouts and one OOM. No backend returned SAT or UNSAT, no
model was emitted, and independent witness replay was therefore inapplicable.
Final conflicts, decisions, and propagations are null because each solver was
terminated before a final record; they are not inferred as zero.

## Decision boundary

Native CNF, CryptoMiniSat CNF-XOR, CryptoMiniSat CNF, and CaDiCaL CNF each
stopped after two selected B4 timeouts. Native CNF-XOR stopped after one B4
OOM. Thus the exact weighted selector circuit and these frozen backends are
exhausted at B4 under the 900-second/16-GiB limits. The campaign cannot show a
sub-`B^4` work slope, cannot run the frozen B8 46-positive/18-negative panel,
and cannot support a B31 oracle or prime-field index-calculus speedup.

The grader's 4,096 words per half and 0.16-second runtime are transparent
enumeration controls, not a conversion between SAT work and group additions.
The solver failures do not decide satisfiability, prove a SAT lower bound, or
refute materially different encodings.

The next distinct lead is RR9/F4 on common-support relations. Its source and
runner must be recovered and checked against exhaustive tiny-field algebra
before benchmarking. It is not a backend for this weighted slot-specific
panel and must remain in a separate result table.
