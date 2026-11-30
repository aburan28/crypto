# Scratch code from the survey, kept as the case record

Nothing in this directory is evidence. These are the one-off scripts the survey's
sub-agents wrote instead of using the repository's native tools; they are kept because
`AGENTS.md` (the section on tooling before scratch arithmetic) asks for the code and output of
every `[SCRATCH-UNCERTIFIED]` number to sit beside the note that quotes it, and because
their defects are part of the case record (`../SURVEY.md` §8.2).

| File | What it was for | Known defect | Native tool that supersedes it |
|:--|:--|:--|:--|
| `reach_checks.js`, `reach_checks.out.txt` | first finite-sum check of lattice-reach formulas (v1) | two errors, per its author: a per-monomial "best vertex" choice that counts one shift twice, and a spurious upper bound on the shared variable | `examples/ic_next10_05_multipoly_lattice.rs` (`research/ic_next10_20261014/05-multipoly-lattice/`) |
| `reach_checks_v2.js`, `reach_checks_v2.out.txt` | corrected finite sums (v2) | section D used `k·m3` where the shared-variable constraints cap the total multiplicity at `m3`; its rising values and the overflow rows at `k = 64, 128` are void | same |
| `star_fix.js`, `star_fix.out.txt` | corrected star formula (v3) | the two-target value 0.012083 and the one-point-sharing value 0.013607 attach to configurations differently from the recorded 0.01398, 0.01361 and 0.01313 | same |
| `sage_check.sage` | Sage checks of the sectioned `S_4` count (125 over `F_1009`), the Legendre `S_3` in symmetric functions, and the characteristic-2 Kummer line | the last two checks had not returned when the agent finished; the run is not reproduced here | `examples/lit2026_w10_coppersmith_bound.rs --part support`; `examples/lit2026_w8_summation_models.rs`; `src/cryptanalysis/koblitz_symmetrised.rs` |

The sympy run behind the monomial counts 13, 439, 5, 43, 1100 and the mpmath run behind
the level-2 theta check were not saved by their authors and are not reproduced; the
numbers are quoted as scratch in `../notes/external_representations.md` and
`../notes/slot_theta_kummer.md`.
