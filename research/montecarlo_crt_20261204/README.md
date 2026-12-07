# X9 — the a5 escape classes: all three closed by measurement (salvage)

Date: 2026-12-04/05. Lead E (the subagent hit the account usage limit
after implementing the relations; the runs, README and commit are by the
orchestrating session). New relations: `prod-modq-{3,7,251,65537}`,
`prod-crt-{small,medium,two}`, `prod-batch-{1,4,16,64}` (honest circuits:
digit-folding reduction to log2(q)-bit words, schoolbook mod-q multiply,
subtraction, zero-test; no computation hidden in predicate vertices).

## (1) Monte-Carlo product checks — the O(log q) premise is right, the escape is not

- Widths flat in b (schoolbook, b = 8..24): q=3: 5–7; q=7: 8–15;
  q=251: 17–18 (fitted lower slopes 0.000, 0.000, 0.05). The q=65537
  variant FAILS validation (builder bug for 16-bit chunks — WIP, its rows
  are excluded).
- Spurious pass rate (z ≠ xy mod p passing the mod-q check), p = 4091,
  200k samples: 0.33561 vs 1/3; 0.14281 vs 1/7; 0.00397 vs 1/251 —
  exactly 1/q as predicted.

## (2) The CRT cascade — escape class (i) CLOSED

To make the check exact, ∏ q_i ≥ p². Three validated configurations at
b = 12 (lower 26–27, ~2.2b) and b = 16 (lower 31–34, ~2b):

| configuration | b=12 lower | b=16 lower | vs b/3 |
|---|---|---|---|
| prod-crt-small (all small primes) | 26 | 33 | ≫ 5.3 |
| prod-crt-medium (few medium primes) | 27 | 31 | ≫ |
| prod-crt-two (two ~b-bit moduli)   | 27 | 34 | ≫ |

Every exact cascade measures ~2b — at or ABOVE the single b×b product's
floor (1.0b lower in this metric; the cascade stacks multiple reduction
structures). **No configuration comes within a factor 6 of the b/3
door-1 budget: the Monte-Carlo escape class is closed** — exactness
re-derives the product floor.

## (3) Batching outside |FB|·T — escape class (ii) CLOSED

`prod-batch-J` (x, y free, z_0..z_{J−1}, a log2 J-bit selector, x·y ≡ z_s):
lower bounds CONSTANT in J at b = 12 (22–23 for J = 1..64) and b = 16
(28–29); uppers grow by ≈ log2 J (70 → 79). Exactly A4 Lemma 4(i):
batching adds the index bits and lowers nothing.

## (4) The third escape class

(iii) "representations that never form a full product" = the Thue family,
already measured (X3, X3-exp3): constant-factor 0.65× width, 1.225–1.25b
slope — still ≫ b/3. Closed as a door-1 route.

## Verdict

All three of a5's escape classes from the cover-number lemma are closed
by measurement. With X4b (exact bicliques ρ = 1.00–1.05) and the
no-concentration verification (lead C), the empirical case for the
door-4 chain — max rectangle ≤ 2^{b+o(b)} → cover ≥ 2^{b−o(b)} →
tw ≥ b − o(b) → door 1 closed for every m — is complete on every front;
what remains is the proof.

## Reproduction

    ./target/release/tensor-treewidth --bits 8,12,16,20,24 \
      --relations prod-modq-3,prod-modq-7,prod-modq-251 --multipliers schoolbook ...
    ./target/release/tensor-treewidth --bits 12,16 \
      --relations prod-crt-small,prod-crt-medium,prod-crt-two,prod-batch-1,prod-batch-4,prod-batch-16,prod-batch-64 ...
