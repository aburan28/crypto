# H115 r=5 random-line control cardinality

Status: open; frozen H115 run censored

## Blocked claim

The frozen H115 Frobenius–Kummer resolvent protocol cannot complete its
planned random-line control family on the first row,
`h115-fp7-a1-b1-r5-d4`, multiplier 1. This blocks a complete independently
checked panel and therefore blocks any candidate-versus-control, decoder,
complexity, or ECDLP conclusion from workflow run
[`48710364216`](https://github.com/isogeny-labs/crypto/actions/runs/48710364216).

## Established evidence

For subgroup order `r = 5`, the frozen random-line construction normalizes a
pair `(left,right)` to the nonzero residue
`left * right^(-1) mod r`. There are at most `r - 1 = 4` such identifiers.
The frozen protocol requires eight distinct random-line controls for each of
its first two curves and each multiplier. The sole retained prefix contains
replicates 0 through 3 with IDs `4,3,1,2`; replicate 4 then fails with
`failed to draw a distinct non-eigen control line`.

The bounded native audit in
`research/h115_frobenius_kummer_resolvent_20261117/qualified-workflow-48710364216-1/`
recomputes the five available predicate summaries and confirms that the four
observed IDs exhaust `(Z/5Z)^*`. The exact frozen verifier independently
reproduces the draw failure and rejects the retained prefix because its
terminal summary is absent. The full result is censored, not negative.
No PCC claim is minted because this bounded custody observation has no
coordinate-only ECDLP evaluator.

This is an exact obstruction for the frozen `r=5` distinct-line control
request. It is not evidence that the candidate mechanism fails generically.

## What would unblock it

A separately frozen prospective protocol must define a feasible control law
before execution. Acceptable choices include sampling random lines with
replacement while retaining replicate identities, or requiring at most
`min(8, r - 1)` distinct normalized IDs and explicitly changing the estimand.
It must add a preflight cardinality assertion for every row, preserve matched
candidate/control accounting, and pass the complete independent verifier and
mutation replay. The H115 run itself must not be rerun or retrofitted.

## Next discriminating experiment

Freeze a successor on the same small panel with replacement and include an
exhaustive `r=5` control census as a separate arm. Compare the candidate row
against both the four-line census and seeded with-replacement replicates,
then require the unchanged native/frozen-verifier/mutation gates before any
larger-row dispatch.
