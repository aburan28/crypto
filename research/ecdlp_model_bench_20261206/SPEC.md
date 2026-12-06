# ecdlp-model-bench v1 — a cryptanalysis capability benchmark for language models

Status: design frozen before data, in the manner of `experiment-protocol`.
Scope: ECDLP and index calculus only. Measures **models**, not algorithms.
Every number this instrument later produces is `[pcc:unverified]` until a
claim record says otherwise.

## 1. What it measures, and what it does not

It scores a language model on five things the lab needs a model to do on
ECDLP work. It does not price an algorithm: `ecbench` does that, in a counted
unit, and this instrument never writes an `ecbench` row, an IC leaderboard row
or a `benchmarks/README.md` row.

A high score here is evidence about a model. It is not cryptanalytic progress.

## 2. The two failure modes of existing benchmarks, and the answer here

**Contamination.** A published item set decays: later models train on it, and
the score stops measuring capability. Answer: items are *generative*. An item
stores a **recipe** (curve selector, factor-base shape, m, seed), not a
question and answer. The runner draws the curve at run time, computes the
answer with the pinned `ic` instrument, and discards it after grading. The
recipe is public; no answer is ever published. Re-running the same recipe with
a different seed yields a fresh item of the same difficulty.

**Judge bias.** The proxy benchmarks used to rank models (GPQA, MMLU-Pro,
SWE-Bench, RULER, IMO-ProofBench) grade free text, and the proof ones grade it
with another model. Answer: no LLM judge anywhere in this instrument. Each of
the five families has a grader that is a program with an exit code.

## 3. The five task families

| id | family | what the model is given | what it returns | grader |
|----|--------|-------------------------|-----------------|--------|
| T1 | predict | curve, factor-base shape, m, budget | numbers: relations, solving degree, rank | numeric, inside a pre-declared band |
| T2 | diagnose | a run log of a failed or degenerate run | one cause label from a fixed vocabulary | exact label match |
| T3 | implement | a plug-in contract and pinned test vectors | source for a factor base, oracle or solver | run it; the vectors pass or they do not |
| T4 | prove | a Lean goal with its imports | a Lean term | `lake env lean`, then `#print axioms` |
| T5 | audit | a result bundle with one injected flaw | the flaw's location and kind | match against the injected flaw record |

T1 tests cost-model intuition, which is what a lead proposal needs. T3 is the
strongest signal, because output that runs cannot be bluffed. T5 tests the
lab's own standing assumption that every producer may be sabotaging the work.

## 4. Controls, seeds and isolation

Under `docs/experiment-seeds.md`, policy `isogeny-labs/experiment-seeds/v1`:

- **A/A arm.** The same model, same items, two independent seed streams. Its
  spread is the noise floor; no two arms are ranked inside it. Measured on a
  deterministic control arm it necessarily reads 0, which says nothing: it has
  to be measured on the model arm itself, where sampling makes it nonzero.
- **Positive control.** `controls/oracle_arm.py` answers every item from that
  item's own recorded ground truth. Full marks on the runnable items is the
  check that the graders accept correct work; anything less means a grader is
  rejecting it. Because it reads the item set, a new item is covered with no
  edit, which a hand-written stub was not: eight items were once added and left
  unvalidated by one.
- **Negative control at chance, not at zero.** `controls/chance_arm.py` reads
  the closed vocabulary out of the prompt and picks from it by hashing the
  prompt: deterministic, replayable, and knowing nothing about the answer. Its
  score is the **chance floor**, and that floor, not 0, is what a model must be
  compared against. A fixed-wrong-answer control was tried first and rejected:
  it eventually coincides with some item's correct answer, and the pressure is
  then to delete the item or narrow its grader to protect the control. That
  happened once, to a legitimate `oom_kill` item, which is now restored. A
  grader's tolerance is set by what is correct, never by what a control emits.
- **Matched inputs.** Every arm sees byte-identical prompts and the same drawn
  curves, by replaying the recipe seed, not by re-drawing.
- **Masked grading.** Arm labels are withheld from the grader's input.
- **Interleaved order.** Arms alternate per item, so drift in an endpoint
  cannot load onto one arm.
- **Retained failures.** Raw transcripts of wrong answers are kept; a score
  without them is not reportable.

## 5. Reported quantities

Per arm, per family: items attempted, items scored correct, and the A/A band.
Cost per item scored correct comes from `tools/token_usage.py`. Refusals and
malformed output are counted separately from wrong answers; collapsing them
hides a model that never attempts the hard items.

No single composite number. A model that wins T3 and loses T1 is a different
tool from one that does the reverse, and the lab uses both.

## 6. Out of scope for v1

Symmetric, hash, lattice and post-quantum families; multi-turn agentic items;
any item whose ground truth needs a run longer than the per-item budget.
