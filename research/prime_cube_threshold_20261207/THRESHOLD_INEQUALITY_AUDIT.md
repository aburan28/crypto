# Inequality direction in the paper's threshold discussion

The pinned [version-2 preprint](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf)
uses the engine-cost expression in two places:

- Equation (3), printed page 22, states an **upper bound** on
  `log₂ T_eng` whose leading displayed term is `e_ℓ c₁ m L (1+o(1))`.
- The threshold discussion, printed page 50, states the corresponding
  **lower bound** on `log₂ T_eng` and attributes it to equation (3).

The cited upper bound alone does not imply the asserted lower bound: in
general, knowing `A≤B` says nothing about whether `A` is at least a positive
term in `B`. In particular, an upper bound on a network-size quantity does
not by itself provide the lower bound needed for the actual engine cost.
There may be another argument for a lower bound, or the discussion may intend
to analyze a particular upper-bound certificate rather than actual runtime;
equation (3) alone does not establish the displayed assertion as written.

This matters for interpreting Table 5 and the local threshold experiments.
The local `threshold.py` and `recurrence.py` calculate when a **specified
coefficient test in a specified model** passes. Their results are not
necessary lower bounds on the actual running time or on all implementations.
They also use the paper's separate Anthropic-engine recurrence rather than
the distinct formal engine in the fixed-`m` Lean theorem. The inequality
issue does not by itself refute the fixed-`m` theorem, the engine's upper
bound, or the numerical arithmetic of the model.

Both passages were checked visually in rendered pages of the same local PDF,
as well as through text extraction. Equation (3) visibly has `≤`, and the
later assertion visibly has `≥`. This visual check matters because a separate
review found that text extraction dropped algebraic-closure bars elsewhere
in this PDF. The file's SHA-256 is
`eacf5acb66cedbd7eb656580322c9770d72f47ad6d95412e3d4e5c87309f696d`, which
matches the pinned upstream PDF. The complete finite cube-root crossover remains
unverified.
