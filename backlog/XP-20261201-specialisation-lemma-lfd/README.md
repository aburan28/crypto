# Lift the Lean LFD bound from m = 2 to all m via the solving-degree specialisation lemma

**Status:** draft. **Created:** 2026-12-01. **Source:** the lab IC thesaurus (2026-11-18) and
`research/summation_polynomial_alternatives_20261130/ADDENDUM_lab_thesaurus_20261201.md`.

## Question

Does the solving-degree specialisation lemma d_F(m) >= d_F(m-1, rho) hold for the Kummer-tower systems at a fixed prime, and with the merged Lean LFD theorem does it decide m = 8 under w = 2?

## Why it changes a decision

The thesaurus ranks this second among prime-field leads and calls it the Lean route to the m >= 8 question. A proof plus the existing theorem would turn the m = 8 decision into arithmetic; a counterexample would kill the route and re-scope the tower program.

## Prerequisites

- note:The lemma is not proved; the thesaurus's contrarian note says a slope about 1/14 per tower bit would exceed alpha*(m,2) at m = 6, 7 but not alpha*(8,1) = 0.156, so the m = 8 decision needs the lemma at the actual k.

## Cost

Desk proof plus small tower checks; the estimate is a planning figure, not measured.

## What "done" means

The result under `research/specialisation_lemma_20261201` with the exact commands and commit, and the
independent check named in `outputs.verify`.

## Not done yet

`PROTOCOL.md` is not frozen and `code.commit` is not pinned.
