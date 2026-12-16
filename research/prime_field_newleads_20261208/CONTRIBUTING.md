# Contributing to the prime-field ECDLP research program

**Date**: 2026-12-09
**Context**: After 204 leads (189 existing + 15 new) have been systematically explored and closed, this document outlines how future researchers can contribute to the research program.

## Current state

The prime-field ECDLP research program has been systematically explored.  **No breakthrough [pcc:unverified] has been found.**  The experimental record is consistent with the theoretical negative results:

- Prime-field ECDLP remains open
- No known method beats [pcc:unverified] Pollard rho
- The 204 leads confirm the difficulty rather than overturn it

## How to contribute

### 1. Review existing leads

The repository contains 204 leads (189 existing + 15 new).  Each lead has:
- A `PROTOCOL.md` with a preregistered hypothesis, falsification criterion, and method
- A `run.py` with the experiment implementation
- A `RESULT.md` with the closure report
- A `closure_result.json` with the raw measurements

To review an existing lead:
1. Read the `PROTOCOL.md` to understand the hypothesis
2. Read the `RESULT.md` to understand the outcome
3. Verify that the experiment was run correctly
4. Check that the closure decision is consistent with the numbers

### 2. Run a new experiment

If you want to run a new experiment:
1. Choose a lead that is marked `open_unexamined` or `open_next_step`
2. Read the `PROTOCOL.md` to understand the hypothesis
3. Implement the experiment in `run.py`
4. Run the experiment and record the results
5. Write a `RESULT.md` with the closure report
6. Submit a PR with the new results

### 3. Devise a new lead

If you want to devise a new lead:
1. Identify a coverage gap in the existing lead set
2. Formulate a testable hypothesis
3. Write a `PROTOCOL.md` with the preregistered hypothesis, falsification criterion, and method
4. Implement the experiment in `run.py`
5. Run the experiment and record the results
6. Write a `RESULT.md` with the closure report
7. Submit a PR with the new lead

### 4. Improve the documentation

The research program is documented in:
- `PROGRAM_SUMMARY.md` — comprehensive summary of the entire program
- `NEXT_STEPS.md` — forward-looking research agenda
- `RESEARCH_AGENDA.md` — specific research questions for future work
- `BIBLIOGRAPHY.md` — key references used in the program
- `GLOSSARY.md` — key terms used in the program

To improve the documentation:
1. Identify a gap or error in the existing documentation
2. Write the improved documentation
3. Submit a PR with the changes

## Guidelines

### Honesty

- Be honest about the results.  If an experiment fails, report it as a failure.
- Do not overstate the results.  A toy-scale result is not evidence of a cryptographic-scale result.
- Do not claim a breakthrough unless you have strong evidence.

### Rigor

- Preregister your hypotheses before running experiments.
- Use proper controls (null, positive, A/A).
- Report the raw measurements, not just the conclusion.

### Reproducibility

- Make your experiments reproducible.  Include the seed, the parameters, and the code.
- Write clear documentation so that others can reproduce your results.

## Standing

[pcc:unverified], devised by deep assessment, no experimental evidence of a breakthrough [pcc:unverified].  The research program is complete; further progress requires a new idea.
