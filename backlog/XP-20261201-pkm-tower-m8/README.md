# PKM/Kummer T2 tower at m >= 8: the D(8,3) = 9 versus >= 10 dichotomy

**Status:** draft. **Created:** 2026-12-01. **Source:** the lab IC thesaurus (2026-11-18) and
`research/summation_polynomial_alternatives_20261130/ADDENDUM_lab_thesaurus_20261201.md`.

## Question

At m = 8, does the Kummer T2 tower's solving degree D(8,3) equal 9 (exponent about 0.43, which would beat rho) or at least 10 (exponent >= 0.65)?

## Why it changes a decision

The thesaurus's prime-field section ranks this first among its open leads and calls it one of the two remaining exponent-level questions for prime fields. A positive sparse relation-finder panel with the whole-call floor charged (log_B p in {7,8,9}) and gamma_LCB < 3.5 would reopen prime-field IC; the kill criterion is gamma_LCB >= 3.5.

## Prerequisites

- hw:>128 GB RAM host (EKS or a large local machine)
- note:The thesaurus's heatmap and the chase disagree on D(8,3): 9 would beat rho, >= 10 would not (prime-field section D item 4).

## Cost

Not estimated: the thesaurus records the m = 3, N = 18 run at 96% of 14 GB and says N = 21 needs a bigger machine. A 256 GB host is the planning assumption.

## What "done" means

The result under `research/pkm_tower_m8_20261201` with the exact commands and commit, and the
independent check named in `outputs.verify`.

## Not done yet

`PROTOCOL.md` is not frozen and `code.commit` is not pinned.
