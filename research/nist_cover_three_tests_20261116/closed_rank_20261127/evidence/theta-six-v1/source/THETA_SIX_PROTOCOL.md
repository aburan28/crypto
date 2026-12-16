# Common theta target on the frozen original factor base

Frozen before execution, 2026-12-09. This continues PR #5265 via PR #7490.
The completed mixed/cross-alias and ramification schedules are immutable.
No completed target enumeration may be rerun.

Question: does the necessary image condition for degree-six divisors in
|3theta| supply a row outside the original rank-six span? Here C is the
retained genus-three plane quartic, H its canonical hyperplane class,
2theta=H, h the original signed four-point H word and kappa=f_*H.
The proposal uses a rational theta class, not an assumed rational effective
bitangent. Over an odd finite field a rational theta characteristic exists
(Poonen--Rains, Remark 3.10 and Proposition 3.6(a), cyclic Galois image).
The known rational point also removes divisor-class descent ambiguity.
For every rational theta, 2f_*theta=kappa. The retained elliptic group has
odd prime order, so all such classes have the same image kappa/2.
Thus W in |3theta| must have sum T=3kappa/2 and satisfies 2W-3h=0 on E.
Riemann--Roch gives l(3theta)=4. These structural arguments remain
literature-backed and not Lean-verified in this study. [pcc:unverified]

Use the recorded C++ arithmetic, exact map/ramification/baseline replay
prefix and unchanged shifted-triple engine. No new scalar-recovery path.
Validate T and rho=T/2 separately in GMP and named OpenSSL. First compare
T against both signs of the eight completed nonzero targets (2rho_ref,
kappa,2kappa,3kappa and the four ramification-pole targets). Also exclude O.
On overlap reuse its completed receipt. For nonempty reuse require its
formal reference witness: discarded sign-opposite rows transform by
2*(2reference-3h) minus the retained weighted row. This certifies a span,
not recovery of every discarded witness. Missing formal witness rejects.

If no overlap, enumerate all unordered triples on the frozen 451-symbol
alphabet (O and both signs of the original 225 columns), retaining repeated
symbols. Compare every shifted triple and stream digest between both group
implementations; compare grouped and indexed-merge joins. Use empty
coefficient reference in that engine, then reconstruct every actual word,
check its sum T in both groups, and form the weighted row 2W-3h. Normalize
weighted signs and keep minimal witnesses. More than 4096 retained rows
rejects completeness. No auxiliary symbol enters a word.

Controls: unchanged engine controls; exhaustive nondecreasing six-word
enumeration over {O,+/-G,+/-2G,+/-3G}, target6G and h=2e_(2G).
Weighted rows must agree exactly with both joins and have rank two.
Test positive and negative receipt reuse against that full span. Reject a
missing formal witness, removed candidate, wrong target, changed weight,
and an isolated numerical unit-row rank gain that fails group validity.
Fixtures must not enter the actual matrix.

For actual rows compare exact independence against both the original six
rows (225 columns) and the retained 237-row/688-column matrix. Recheck full
minus auxiliary rank; require auxiliary rank231. Any positive image row is
only a candidate. Establishing the goal still requires its actual theta,
divisor/RR/KM realization and separate elliptic and elimination replay.
A complete zero result bounds this original signed image domain for every
rational theta, without claiming to have constructed the theta classes.

Limits: local execution, one CPU, 1GiB address space, build<=300s, native
worker<=600s, dense<=256 rows/1024 columns, source<=3000, rows<=4096.
Execute run-theta-six.sh evidence/theta-six-v1 once; outer task-card timeout
1560s, no retry. Plan runs only replay, overlap and controls; full skips new
enumeration on overlap. Freeze source/input, binary, pre-call and post-call
manifests with argv, exits and costs. Keep failed attempts unchanged.

Compile-only validation is a separate software check, not execution of this
research protocol. Exact command: `bash run-theta-six.sh
validation/theta-syntax-v1 syntax-only`, called from the study directory
(the script also changes to that directory itself). Outer timeout330s,
one CPU, 1GiB, compiler timeout300s, strict C++17 `-fsyntax-only`.
This mode copies frozen inputs but does not execute arithmetic, link a
binary, evaluate controls, or produce an experiment result. Do not describe
its success as a passed theta search. A failed checkpoint gate still blocks
both plan and full research workers. Sources remain a proposal until run.

Sources checked: recorded native study and frozen THREE_TRACE_PROTOCOL.md,
RAMIFICATION_MIXED_POLE_PROTOCOL.md, SHIFTED_SIX_PROTOCOL.md and their
receipts. KB unavailable (MCP absent; wrapper executable absent).
Poonen--Rains: https://math.mit.edu/~poonen/papers/selfcup.pdf
Ottaviani sections1.1/4.2: https://doi.org/10.1007/s11565-024-00528-2
Bruin--Lewis section2:
https://www.math.auckland.ac.nz/~sgal018/ANTS/papers/Bruin-Lewis.pdf
No novelty, smoothness certificate, complete formalization or additional
verified rank is asserted by this protocol.
