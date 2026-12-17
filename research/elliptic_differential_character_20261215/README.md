# An additive differential character for scaled points

The main statement is `ActualDifferential.signed_tuple_ne_zero` in [Character.lean](Character.lean). It concerns a function field. Specializing the variable to a finite field element can change the conclusion. [pcc:unverified]

Let the constant field have odd prime characteristic p. Take a smooth short model with equation y² = x³ + ax + b and a ≠ 0. Let T contain only nonzero scalars and no opposite pair. Over a splitting field of the scaled radicands, choose one point with x-coordinate tX for each t in T. For any signed tuple of fewer than p positions, an odd number of occurrences of one label rules out a zero sum. The signs may vary independently. The theorem gives a sufficient condition only.

## Proof

1. The scaled cubics have distinct square classes under the stated exclusions. Their root signs give distinct characters of the splitting-field automorphism group. The integral projector isolates a selected label without division.
2. If a relation vanished, the selected point would be annihilated by the group order times its signed coefficient. The group order is a power of two. The coefficient is odd with absolute value less than p. Hence this integer has nonzero image in the field.
3. Extend the polynomial derivative through localization and the separable splitting field using Kähler differentials. On smooth points set the value to D(x)/(2y) for y ≠ 0 and to zero at infinity and at y = 0. Both tangent coordinates determine the value uniquely, including when the sum has zero ordinate. The proofs cover chords, doubling, inverse pairs and infinity.
4. This additive character sends each selected point to a nonzero value because D(tX) = t. An annihilator with nonzero image would force that value to vanish.

This uses standard differential algebra. It does not provide a public-coordinate ECDLP algorithm, finite-field coverage, witness extraction, or a bit-cost estimate. No benchmark or PCC record accompanies this mathematical component.

## Replay

Use Lean 4.35.0 and a Mathlib checkout at `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2` with the matching dependencies and Mathlib cache installed. From this directory run

```sh
bash replay.sh /path/to/mathlib
```

The script builds both local dependencies and the integrated proof in a temporary directory. It compares the integrated axiom output byte for byte with [expected.txt](expected.txt). A successful replay prints 102, counting the requested declarations including earlier lemmas and definitions. The comparison covers printed dependencies. No independent kernel replay or repository-wide gate is claimed. [pcc:unverified]
