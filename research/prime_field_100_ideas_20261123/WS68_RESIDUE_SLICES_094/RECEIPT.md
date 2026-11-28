# #94 exact coordinate-residue filter on public EC pair relations

Frozen `PROTOCOL.md`, source hashes, and checkpoint `checkpoint.exit=2` for missing `.resume/RESUME.md`; Conductor T-13620 held this unique directory. The user's authorized bounded local bypass admitted this public E/F40009 panel, no cloud or third-party target. Curve y²=x³+x+12 has prime order39901, G=(0,12023), coordinate-selected Q=(69,12205), B16 first liftable x points. The two GP/PARI 2.17.3 arms use the same 208 ordered aG then aG+Q candidates to rank stop. Direct arm uses the prior full-point-key Map [pcc:unverified]; nested arm groups the same 1,024 signed pair sums by `(x mod8,y mod8)`, filters a candidate residual by `(x mod64,y mod64)`, then compares the full point key. Infinity has its own bucket. Exact equality implies both residue equalities, so this filter has no false negatives *relative to the precomputed pair table*. It supplies no predictor of an EC decomposition before that table and the candidate residual point exist. This is a bounded EC translation of the residue-slicing idea, not a sieve of integer prime evaluations.

| Charged quantity | Direct full-key map | Nested residue filter |
| --- | ---: | ---: |
| Pair setup EC additions | 1,024 | 1,024 |
| Residual lookup EC additions | 6,656 | 6,656 |
| Witness verification EC additions | 324 | 324 |
| Total listed collection EC additions | 8,004 | 8,004 |
| Map queries | 6,656 | 6,656 |
| Additional coordinate residue operations | 0 | 30,592 |
| Coarse bucket-record scans | 0 | 104,277 |
| Medium-residue survivors | — | 1,732 |
| Exact signed witnesses | 162 | 162 |
| Base/augmented rank | 16/17 | 16/17 |
| Target scalar | 4,100 | 4,100 |
| GP cold CPU/wall ms, one run | 23/30 | 72/80 |
| `/usr/bin/time -l` user/real s, one run | 0.03/0.07 | 0.08/0.11 |

The full `rel=` and `target ` streams compare byte-exact (`relation_diff.exit=0`), including all 208 target probes and 17 independent rows. Both sources point-check all accepted witnesses, solve scalar4100, and independently run the same-target Floyd rho: 333 iterations, 1,000 listed group additions, scalar4100 point-checked. Neither lookup arm reduces EC additions; both require at least 8,004 before separately listed scalar multiplication and other setup/field work. The nested arm adds bucket scans and residue arithmetic. One fixed-order timing is diagnostic rather than a statistical speed ratio.

Independent native `verify.rs` re-counts E(F40009), reconstructs the B16 pool/Q, checks all accepted EC point identities, every rank transition, the target scalar and rho, and the S4/group equivalence on 851,968 triples / 6,815,744 sign patterns per arm. Both final verifier exits are zero with empty stderr. A separate native `filter_verify.rs` rebuilds the pair table and all residual points, checks every target's witness count and independently reproduces all nested filtering counters and the 8,004-add accounting. Its final exit is zero. Two compile failures of this supplemental verifier (a stray delimiter and a dangling derive attribute) are preserved with source/error snapshots; neither producer input nor protocol was changed. The GP stderr contains `/usr/bin/time` records but no GP error marker. Binaries remain local under `/tmp`, hashes recorded; all final evidence hashes verify.

This exact predicate tests whether nested coordinate slices improve [pcc:unverified] an already available pair-table lookup. It does not instantiate the proposal's prime-factor evaluation or show a way to generate EC relations without the 1,024-pair setup and 6,656 curve-group residual operations. A distinct algebraic map with lower setup/probe cost would be needed to revive that broader claim. No PCC ID was minted: one target does not meet the all-nonzero-scalar coordinate-input gate in AGENTS.md. `SHA256SUMS` covers source/raw files but excludes this receipt and itself.
