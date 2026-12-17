# Assessment and follow-up ideas for the elliptic-net L[1/2] ECDLP preprint

Date: 2026-12-16. OpenCode session `ses_d82e07892ffeNqDKilxH8hLjN5`, Conductor
T-920, PR #8503. Follows the import in #8444 and the follow-ups #8446, #8447,
#8448.

- `ASSESSMENT.md` — what is claimed, what the evidence covers, the six-stage
  architecture as read, the Lean statement of Theorem 1.1 as read, relation to
  the lab's earlier no-go results, a new finite check of Lemma 6.1, and a risk
  ranking by section.
- `IDEAS.md` — ranked follow-up ideas with prediction, kill criterion and cost.
- `shell_weights_check.py` — exact enumeration of the Lemma 6.1 counts
  `a_j(z)` and solvability tests (exact over Q for small instances, modular
  rank for larger ones), plus the least truncation that works. Standard
  library + numpy; `python3 shell_weights_check.py` (about 30 s), `--quick`
  for the exact instances only.
- `shell_weights_transcript.txt` — output of the full run.

No PCC claim is minted; all prose claims are tagged `[pcc:unverified]`.
