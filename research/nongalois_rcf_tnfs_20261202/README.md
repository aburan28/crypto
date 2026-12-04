# LEAD-TRF-nongalois-rcf-tnfs-base: non-Galois ray class fields of Q(√−3) as TNFS base fields

PR #6619 · 2026-12-02 · standing **[pcc:unverified]** · native PARI/GP 2.15.4 · no sieve run, no speed or attack claim.

Suggestion examined, from an external chat: use non-Galois ray class fields of the Eisenstein field
K = Q(√−3) as TNFS base fields for the GF(p¹²) targets of BLS12-381 and BN254, and use them to carry
an attack from one curve to the other. The named example is
H_39 = Q[y]/(y⁸ − 2y⁶ − 3y⁵ + 3y⁴ + 3y³ − 2y² + 1).
Protocol: [PROTOCOL.md](PROTOCOL.md), frozen in commit `983aa8ec45` before any mod-p computation.

## Result

**Closed at gate G2.** None of the fields is admissible as a TNFS base for either curve. The preregistered prediction held.

- **G1 (certificate, `gp/certify_h39.out`).** H_39 is as described. It has degree 8, signature (0, 4) and disc = 3⁶·13³.
  |Aut(H_39/Q)| = 4, so it is **not Galois** over Q; its Galois closure has degree 32. It contains K as its only
  quadratic subfield, and H_39/K is **cyclic of degree 4**. Its conductor is 𝔭₃·𝔭₁₃ (ideal norm 39, which explains the name),
  and the ray class group mod that conductor is C₄, so H_39 is the full ray class field of conductor 𝔭₃𝔭₁₃. The conductor
  is not stable under complex conjugation, which is why H_39 is not Galois over Q.
- **G2 (admissibility, `gp/admissible.out`, figure `g2_admissibility.svg`).** TNFS needs h irreducible mod p,
  i.e. p inert in Q[t]/h, with deg h | 12. Both primes are ≡ 7 (mod 12), so p splits in K.

| field | contains K | BN254 residue degrees | BLS12-381 residue degrees | G2 |
|---|---|---|---|---|
| control t²+1 | no | [2] | [2] | PASS (positive control) |
| control K = Q(ζ₃) | yes | [1,1] | [1,1] | FAIL (negative control) |
| H_39 (deg 8; 8 ∤ 12 anyway) | yes | [1×8] (splits completely) | [4,4] | FAIL |
| H_39 quartic x⁴−x³−x²+x+1 | yes | [1,1,1,1] | [2,2] | FAIL |
| 3 quadratic + 7 quartic subfields of the degree-32 Galois closure (7 of the 10 omit K) | mixed | none inert | none inert | all FAIL |

The Galois closure has no subfields of degree 3 or 6.

## Why it fails (the structural reason, not specific to H_39)

Every ray class field of K contains K. If p ≡ 1 (mod 3), then p splits in K, so p is not inert in any
field containing K. This holds for **every** BN and BLS prime: they are j = 0, CM by Z[ζ₃], so p ≡ 1 (mod 3).
The construction therefore fails for this whole curve family, not only for H_39. That includes the
BLS12-381 → BN254 transfer, because both primes are ≡ 7 (mod 12). Galois or non-Galois makes no difference to
this: what decides it is inertness. Subfields of the Galois closure that omit K are not ruled out by this
argument, but all seven of them (2 quadratic, 5 quartic) fail empirically for both primes.

## Lean proof (2026-12-03)

The structural reason above is proved in Lean as a generic theorem, in `lean/SplitPrimeNotInert.lean`.
Let L be a number field whose ring of integers contains a root ω of X²+X+1, i.e. L ⊇ Q(√−3),
and let p ≠ 3 be a prime such that X²+X+1 has a root mod p. Then p·𝓞_L is not prime: p is not
inert in L. That covers H_39 and every other ray class field of Q(√−3).

Instances `bn254_not_inert` and `bls12381_not_inert` take the primality of the two primes as an
input; p ≡ 1 (mod 3) is proved in Lean. The proof gate passes (9 theorems, 0 trusted, standard
axioms only). See `lean/RECEIPT.md` and `lean/PROOF_MAP.md`; the PROOF_MAP fidelity table lists
what is *not* formalized (the Dedekind–Kummer bridge and the PARI/GP per-field factorizations).

pcc claim `PCC-20261203-45cf81` (kind `theorem`, `lean` proofs). Local `pcc verify` passes; the
standing becomes verified only when CI on `main` signs the verdict.
`PCC-20261203-89ffa0` (kind `statement`) pins the GP outputs.

## Relation to prior art in this repository

The result agrees with the kill of MP-number_theory-2 (ray-class Artin symbol, relabelling) and with the
barrier IDEA-20261109-5c783a (PR #3243), but it rests on a different obstruction, inertness at p.
Cost model context: `research/lead_sweep_20261110/LEAD-TRF-pairing-target-field-recost/`.

## Not covered

Ray-class or non-Galois polynomials placed on the f/g (top) sides of exTNFS, where only a common
irreducible factor mod p over GF(p^η) is required, would be a different lead. It has not been examined here.

## Files and reproduction

| file | what |
|---|---|
| `PROTOCOL.md` | gates G1–G3 and the G2 prediction, frozen before computing |
| `gp/certify_h39.gp` → `.out` | G1 certificate |
| `gp/admissible.gp` → `.out` | G2 with positive and negative controls |
| `render.py` | layout only, parses the `.out` files into `g2_admissibility.svg` and `REPORT.typ` |
| `REPORT.typ`, `REPORT.pdf` | report |

```sh
gp -q gp/certify_h39.gp < /dev/null    # PARI/GP >= 2.15
gp -q gp/admissible.gp  < /dev/null    # about 1 min
```

The computation is deterministic, with no randomness and no seeds. Sources checked: the research-kb MCP was not
available in this container, so grep over this checkout was the fallback (records cited above).
