# Proposal: extend the wall-reference rule to the families the audit found weak

**Status: a proposal, not a rule.** AGENTS.md §12 is a normative contract and this file does not
change it. It states a gap, the evidence for it, and the smallest edit that would close it. The
decision is the owner's.

## The gap

AGENTS.md §12 already says the wall reference is "the fastest rho for the curve family, never the
untuned `rho.negation`", and names two: `rho.signed_frobenius_strong` on Koblitz curves and
`rho.prime_fast` on prime curves. It names none for hyperelliptic Jacobians, for cover and
transfer families, or for multi-target work.

`research/rho_reference_audit_20261121/AUDIT.md` enumerated 37 of this lab's IC-at-or-below-rho
rows and found no generic prime-order or standard Koblitz row robust, every wall-time row either
already reversed or at risk, and the weakness concentrated in exactly the families §12 is silent
about. Four of those rows were then executed under frozen protocols. All four sit outside §12's
named branches [pcc:unverified].

## What the four executed studies measured

Each number is an unverified assertion from its own study, with that study's host and isolation.

| family | lever | measured | study |
|:--|:--|--:|:--|
| elliptic cover, `F_{q^4}` | threads, batched affine walks, one shared inversion per batch | about 14x the scalar walk's steps per second | `research/humbert_genus5_cover_20261021/next_leads_20261120` |
| elliptic cover, `F_{q^4}` | SIMD lane kernel on top of the above | a further 3.6-4.5x | `.../slope_20261120` |
| genus-3 hyperelliptic | the repository's own fast Jacobian law (`FastJ`) in place of Cantor | 2.512x the field work per group operation | `research/rho_audit_rerun_B_20261229` |
| genus 6-10 hyperelliptic | a genus-generic Nagao-style law in place of Cantor | 1.06-1.87x | `research/rho_audit_row8_20261231` |
| GHS-weak, `E_0/F_{q^3}` | batching the inversion of the negation walk | nothing: inside the A/A noise, and slower at one q | `research/rho_audit_rerun_C_20261229` |
| multi-target, 2^24-2^28 | a batched distinguished-point walk against the tuned retention walk | 0.83-0.92x at `h = 0` | `research/rho_audit_rerun_A_20261229` |

Two readings matter more than the individual numbers [pcc:unverified]:

- **A lever that pays in one family can be dead in another.** Batching the inversion is worth
  about 4x in the genus-5 cover walk and nothing at all in the GHS-weak walk. A rule that names a
  lever rather than a per-family reference would get this wrong.
- **The fast-group-law lever decays with genus**, 2.512x at genus 3 against 1.06-1.87x at genus
  6-10, because the reduction loop, not the extended gcd or the inversions, dominates as genus
  grows. A single hyperelliptic factor would be wrong at one end or the other.

## The smallest edit that closes the gap

Add to §12's wall-reference sentence, after the prime branch:

> On hyperelliptic Jacobians the wall and counted references are priced with the fastest group law
> the repository has for that genus, not with Cantor: `FastJ` at genus 3 and 4, the genus-generic
> Nagao law above genus 4. On a cover or transfer family the reference is a walk with the
> negation map and the family's own cheapest arithmetic, and a study that leaves a lever untried
> says which and why. For multi-target work the reference is the best of the tuned retention walk
> and a batched distinguished-point walk, per instance.

And one sentence of standing, which is the audit's real finding:

> A reference weaker than the arm it is compared against is not a matched reference. Where no
> strong reference exists for a family, the comparison is reported as unranked rather than as a
> win.

## What this proposal does not claim

- It does not claim the listed references are optimal, only that they are the strongest this
  repository has measured for those families [pcc:unverified].
- The four studies are L0, unverified assertions with no `VALIDATION.json`. None is leaderboard
  evidence, and this proposal is not a claim about any row's standing.
- The genus-6-10 Nagao law is, at the time of writing, inside a study directory. Promoting it into
  the crate is PR #34; until that lands, the hyperelliptic clause above names a law a study cannot
  call.
- No measurement was taken for this proposal. Every number is quoted from a study that has been
  independently verified, including the two that were verified only after a repair round.
