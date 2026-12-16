# Pencil discriminants as a smoothness representation

**Date**: 2026-12-10
**PR**: https://github.com/isogeny-labs/crypto/pull/7597
**Status**: candidate mathematics, novelty-unverified; two frozen local toy
cases executed in PR #7611 with a negative development case and an inconclusive
holdout; `[pcc:unverified]`.

## Idea

Fix a net of plane cubics.  A target point `Q` imposes one linear condition on
the net and thereby selects a pencil.  The discriminant of that pencil is a
homogeneous polynomial recording its singular members.  Shared factors between
two target discriminants identify shared singular members and become candidate
relation witnesses.

This is a genuinely different object from a point coordinate or a decomposition
envelope: it represents a point by the singular-fibre spectrum of an algebraic
pencil.  The research question is whether that spectrum exposes factor-base
relations at lower charged cost than direct enumeration or Semaev solving.

## Files

- `THEORY.md`: net/pencil construction, discriminant covariance, shared-factor
  semantics and obstructions.
- `PROTOCOL.md`: exact experiment and positive/negative/obstructed/inconclusive
  closure conditions.
- `SOURCES.md`: KB receipt, current repository records and literature.
- `RUN.md` and `seed-manifest.json`: native execution commands and frozen public
  development/holdout inputs.
- `native/pencil-discriminant/`: dependency-free Rust implementation and tests.
- `RESULTS.md`, `results.svg`, `results.png` and `RESULTS.pdf`: the two-case local
  diagnostic, its visual and its rendered report.
- `runs/`: raw JSON, same-source development replay and stderr records.

A shared discriminant factor is not automatically a group relation.  The local
run recovered zero exact relations and supplies no efficient algorithm,
cryptographic-scale result or performance claim.
