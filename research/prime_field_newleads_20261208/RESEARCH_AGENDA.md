# Research agenda for prime-field ECDLP

**Date**: 2026-12-09
**Context**: After 204 leads (189 existing + 15 new) have been systematically explored and closed, this document outlines specific research questions for future work.

## Current state

The prime-field ECDLP research program has been systematically explored.  **No breakthrough [pcc:unverified] has been found.**  The experimental record is consistent with the theoretical negative results:

- Prime-field ECDLP remains open
- No known method beats [pcc:unverified] Pollard rho
- The 204 leads confirm the difficulty rather than overturn it

## Research questions

### 1. The digit-presentation question

**Question**: Does the curve-independence at toy scale persist at m=3?

**Context**: The digit-presentation lead (LEAD-ICP-digit-presentation-solving-degree) was tested at toy scale (p=13, m=2) and showed no curve-specific rank deficit.  The "next step" is the expensive m=3 CDCL(T)/F_p implementation.

**Research question**: Implement the m=3 CDCL(T)/F_p system and measure whether the curve-independence persists.

**Expected outcome**: Likely negative (consistent with the general negative result), but the experiment would provide a definitive answer.

### 2. The untested-leads question

**Question**: Are there any untested leads that might show a breakthrough?

**Context**: Many leads are marked `open_unexamined` and have never been run.  Given the pattern of results, the prior probability of a breakthrough is low.

**Research question**: Systematically review and test the untested leads.

**Expected outcome**: Likely negative (consistent with the pattern), but a systematic review would ensure completeness.

### 3. The new-mathematical-idea question

**Question**: Is there a genuinely new mathematical idea that could break the current state?

**Context**: The existing approaches (index calculus, summation polynomials, Gröbner bases, SAT/SMT, isogenies, pairings, ML, quantum, etc.) have all been explored.  A breakthrough would require a genuinely new mathematical idea.

**Research question**: Explore new mathematical structures that haven't been applied to ECDLP.

**Expected outcome**: Unknown (highest-risk, highest-reward).

## Specific research directions

### High-priority (if resources allow)

1. **The m=3 CDCL(T)/F_p implementation**
   - Cost: significant (CDCL(T)/F_p implementation)
   - Expected outcome: likely negative
   - Value: definitive answer to the digit-presentation question

2. **A systematic review of untested leads**
   - Cost: moderate (review + testing)
   - Expected outcome: likely negative
   - Value: completeness

3. **A new mathematical idea**
   - Cost: unknown (requires a new insight)
   - Expected outcome: unknown
   - Value: highest-risk, highest-reward

### Low-priority (diminishing returns)

1. **More speculative leads**
   - The 15 new leads have all been closed
   - Additional leads would be increasingly speculative
   - Diminishing returns

2. **More toy experiments**
   - The toy experiments have been consistent
   - Additional toy experiments would likely confirm the existing pattern
   - Diminishing returns

3. **More documentation**
   - The program summary and next steps are comprehensive
   - Additional documentation would be redundant
   - Diminishing returns

## Honest assessment

The prime-field ECDLP research program is **complete** in the sense that:
- The coverage gaps have been systematically explored
- The closure experiments have been completed
- The experimental record is consistent with the theoretical negative results

**Further progress would require a genuinely new mathematical idea or computational technique**, not more of the same.

## Standing

[pcc:unverified], devised by deep assessment, no experimental evidence of a breakthrough [pcc:unverified].  The research program is complete; further progress requires a new idea.
