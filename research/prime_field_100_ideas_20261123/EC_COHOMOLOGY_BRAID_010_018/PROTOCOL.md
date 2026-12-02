# Bounded analytic EC screens for original items 10 and 18

Frozen 2026-11-28 before the control calculation. These are natural, explicit EC translations of two source proposals, not implementations of the unspecified broader mechanisms. The submitted list proposes (10) using Tate–Shafarevich obstructions of auxiliary elliptic curves to generate smooth relations and (18) using braid-group relation trivializations to discover smooth relations. The user restricts this task to `E(F_p)`. No cloud, external target, or private data. Local-only checkpoint bypass was previously authorized; `.resume/RESUME.md` is unavailable in this checkout. `[pcc:unverified]`

## Frozen premises and exact proofs to check

**10, finite-field torsor translation.** Take an auxiliary elliptic curve `A/F_q` and use a nonzero torsor class in `H¹(F_q,A)` as an obstruction/rejection signal for an EC relation candidate. This is the most direct finite-field analogue of the proposed obstruction, without a number-field lift. Lang's theorem says the map `L:A(\bar F_q)→A(\bar F_q)`, `P↦Frob_q(P)−P`, is surjective for a connected algebraic group over a finite field. The quotient representing `H¹(F_q,A)` is therefore zero; no candidate can be distinguished by a nonzero class of this type. The bounded control uses `A/F_5:y²=x³+x+1`, its quadratic extension F25, and the cyclic-extension identity `H¹(Gal(F25/F5),A(F25))=ker(1+F)/im(F−1)`. Enumerate every point and check exact equality of the trace kernel and Frobenius-difference image. This finite-extension check corroborates but does not prove the absolute theorem. A number-field auxiliary torsor is outside this premise and still needs an explicit costed map to signed `E(F_p)` rows.

**18, homomorphic braid translation.** Let `h:B_n→E(F_q)` be a group homomorphism into the abelian point group. Adjacent braid generators obey `σ_i σ_{i+1} σ_i=σ_{i+1} σ_i σ_{i+1}`. If their images are `a_i,a_{i+1}`, additivity gives `2a_i+a_{i+1}=a_i+2a_{i+1}`, hence `a_i=a_{i+1}`. Every generator has one image `T` and `h(w)=exp_sum(w)·T`; braid trivializations add no point relation beyond the ordinary exponent sum under this translation. Exhaustively check the B3 relation for all ordered pairs of `A(F5)` points and verify that exactly the equal-image pairs satisfy it. A nonhomomorphic encoding or an auxiliary nonabelian group with a proved return to target-point identities is outside this premise and remains unspecified.

## Frozen small control

PARI/GP source `CONTROL.gp` enumerates all of `A(F5)` and `A(F25)` on the fixed equation, computes the Frobenius trace kernel and difference image, then every ordered pair of B3 generator images. Require `#A(F5)=9`, `#A(F25)=27`, `ker trace = im(F−1)` as exact point sets, and braid-satisfying pairs exactly the diagonal. Record GP stdout, stderr and shell exit separately. GP may return exit zero after parse errors, so acceptance also requires empty stderr and both completion lines. One bounded run; preserve failures before a separately frozen repair. Source hash and exact command are appended before execution.

Frozen `CONTROL.gp` SHA-256 `8628b945efa13342ab158420f53f27bfd3b2a63df7641fc2575ce87f3c3b99b8`. Execute exactly once:

```
gp -q research/prime_field_100_ideas_20261123/EC_COHOMOLOGY_BRAID_010_018/CONTROL.gp > research/prime_field_100_ideas_20261123/EC_COHOMOLOGY_BRAID_010_018/CONTROL.stdout.txt 2> research/prime_field_100_ideas_20261123/EC_COHOMOLOGY_BRAID_010_018/CONTROL.stderr.txt
control_status=$?
printf 'gp=%s\n' "$control_status" > research/prime_field_100_ideas_20261123/EC_COHOMOLOGY_BRAID_010_018/CONTROL.exit.txt
```

## Observed control and scope

The one frozen run returned `gp=0`, empty stderr, and both completion lines. Source SHA-256 is as frozen; stdout SHA-256 `76c6cb1e8b9afee833a7be3a2d44c4d61da2e88357ea6e18f89baa8afbc7b3e1`. It enumerated 9 points of `A(F5)` and 27 of `A(F25)`. In the latter group the trace kernel and Frobenius-difference image were the same exact 3-point subset, so this quadratic-extension cocycle quotient has one class. For B3 it checked all 81 ordered image pairs; exactly 9 satisfied the braid relation and those were exactly the equal-generator pairs. No stochastic selection or target logarithm was used.

The mathematical conclusions do not depend on these small counts: [Lang, *Algebraic groups over finite fields* (1956)](https://doi.org/10.2307/2372673) supplies the connected-group Frobenius-minus-identity surjectivity used for `H¹(F_q,A)=0`, and the braid conclusion follows by subtracting the two sides of its defining relation in the abelian target. The Tate–Shafarevich group is a global-field object; this finite-field `H¹` screen is its natural torsor analogue, not a claim about a number-field auxiliary curve. The results rule out only the stated natural EC translations. A number-field torsor with a sound return to signed point identities, or a nonhomomorphic braid encoding with an exact inverse, remains an unprovided construction.
