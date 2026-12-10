# A separate deterministic prime-field lead

The November 23, 2026 [Liu–Zhang–Ren preprint](https://opencryptology.org/2026/3020)
claims a deterministic `p^o(1)` algorithm for prime-order elliptic curves
over `F_p`, conditional on the stated tensor-contraction construction. This
is a separate claimed result from Kaarelson's fixed-`m` theorem. Neither the
underlying premise nor this preprint's end-to-end claim was independently
verified in this review.

An independently authored December 2026 [cost critique by Saroha](https://opencryptology.org/2026/3145)
analyzes the November 23 specification. Its Theorem 4.2 claims that, for
`2^20 ≤ p < 2^(2^(2^524279))`, the specified algorithm takes more work than
exhaustive search on the stated group classes. The argument concerns its
specified direct-summation fallback, not a lower bound on all implementations
or all discrete-log algorithms. The same critique proposes a different
parameter choice; its analysis and the original asymptotic claim have not
been independently checked here. The journal metadata says the first preprint's
record was updated December 3, while the PDF inspected is dated November 23;
do not assume the critique applies unchanged to any later revision.

A small independent parameter check agrees with a necessary part of the
critique: the preprint sets `m=max(2,ceil(ceil(log2(b+2))^(1/4)))`, where
`b=ceil(log2 p)`. Therefore `m=2` for every `1 ≤ b ≤ 65534`, and `m=3` at
`b=65535`. Saroha's residual-network bound gives `ρ≤log2(4m)`, so in that
first range `ρ≤3`; with the preprint's `ε=2^-17`, the recursion cannot
start under the critique's stated interface. The simple integer check is:

```text
python3 -c 'a=lambda b:(b+1).bit_length(); m=lambda b:max(2,next(x for x in range(1,5) if x**4>=a(b))); assert all(m(b)==2 for b in range(1,65535)); assert m(65535)==3; print("PASS")'
```

This checks parameter arithmetic, not the cost theorem, recursion interface,
or the correctness of the full paper. Nor is the critique's bound a cube-root
crossover; it concerns an implementation of a different proposed algorithm.
The source [open-problem tracker](https://isitsolved.com/open/IIS-O-0014)
describes these ECDLP claims as unconfirmed.

Source-fidelity warning: the web PDF text extraction inverted ceiling/floor
symbols and dropped an exponent in places. The independently downloaded PDF
text and the critique's HTML abstract were checked instead. PDF SHA-256 on
2026-12-09: LZR `a3dce4f9939394d74dc1b273408d09c3e47586bb0a80fb0264a0d5a990fc1023`;
Saroha `4e47e35e2ab41633988df5306ed133c5a06faf7c483379b82920a829c53bd37d`.
