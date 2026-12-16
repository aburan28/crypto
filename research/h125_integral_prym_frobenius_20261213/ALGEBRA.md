# H125 integral invariant derivation

All statements are scoped to integer triples `(t0,t1,t2)` satisfying

```text
t0+t1+t2=0,
t0=t1=t2 (mod 3).
```

Write

```text
e2=t0*t1+t1*t2+t2*t0,
e3=t0*t1*t2.
```

Squaring the zero-sum identity gives

```text
0=t0^2+t1^2+t2^2+2*e2,
-e2=(t0^2+t1^2+t2^2)/2.
```

Thus `-e2` is a nonnegative integer. If the common residue is `a`, then
`e2=3*a^2 (mod 3)=0`, so the exact quotient `-e2/3` is integral. The feature

```text
((-e2/3) mod 5, e3 mod 5)
```

is unchanged under all permutations of the trace triple. It is consequently
unchanged when a coordinate isomorphism merely permutes cubic-twist classes.

Two distinct exact `(e2,e3)` pairs cannot arise from one fixed unordered trace
triple. Therefore observing two on one fixed curve refutes only the narrow
claim that this exact integral trace multiset is forced by the base-curve
order. Reduction modulo five can still collapse, and target variation alone
does not imply a scalar relation.

The planned Lean file will formalize these integer facts and the conditional
radix-five recursion. It will not formalize Kummer normalization,
Riemann--Hurwitz, Prym existence, point counting or a scalar-digit identity.
