# Reusing the basis when adding loop and circle inequalities

The two challenging point checks from
[#8323](https://github.com/isogeny-labs/crypto/pull/8323)
both passed at 1.99805 with more refinement rounds. The cost
of repeatedly solving a larger linear program from scratch
made extending those checks to regions expensive.

At the center of a region put the seven mass rows first.
With basic variables B and nonbasic variables F, write

    B = b − T F.

For a new inequality a_B B + a_F F ≤ d append a basic slack

    s = d − a_B b − (a_F − a_B T) F.

Thus a violated cut initially has negative slack. Giving this
slack zero price preserves the previous dual objective. A dual
simplex step can restore feasibility without restarting the
whole search. In particular, for a negative row k, a column j
with T_kj < 0 can increase that basic variable. For objective
value z₀ − c·F with c≥0, minimizing c_j/(−T_kj) over such
columns preserves dual feasibility in exact arithmetic.

The implementation permits numerical near ties and retries
the primal solver after the repair. These operations only
propose equation multipliers and directions. Corner acceptance
independently recomputes a bound using the cost inequalities
before pivots and before perturbations. Success does not
depend on trusting the resulting floating-point basis.
