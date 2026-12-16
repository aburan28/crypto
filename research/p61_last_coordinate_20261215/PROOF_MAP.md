# Last-coordinate proof map for PR #8421

The [projective proof](../p61_projective_degree_20261215/REPORT.md) uses all fourteen coordinates. Its Lean portion checks degree arithmetic and an implication from lists of local orders. The [word proof](../p61_word_energy_20261215/REPORT.md) identifies the remaining per-tuple bound and shows why unconstrained order records alone cannot prove it. Here the final test uses a polynomial in a displacement variable, with explicit divisibility conditions at each occupied parameter. [pcc:unverified]

The shared knowledge base executable was unavailable. The [earlier inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) records the CryptoLean review. The relevant Mathlib tools are polynomial degree, root multiplicity, counts in a multiset, finite sums and Fin.append. The [pinned sources](sources.sha256) include the imported proofs and controls. [pcc:unverified]

| Step | Source | Verification boundary |
|---|---|---|
| Nonzero polynomial | Width | Shift a coefficient list by Horner evaluation. Take the lowest nonzero coefficient. |
| Local orders | Order, Local | Count factors whose constant terms vanish. A congruence of polynomials to precision d is an input. |
| Global count | SumRoots, Bound | Enlarge the parameter image by the root support and sum the multiplicities. |
| Simple roots | Jets, Slots | Lift one signed ordinate to arbitrary finite precision. |
| Common labels | Compare, Prefix | Read all fourteen labels and root equations from #8419. Cancel the first thirteen terms under the group hypotheses. |
| Sign index | Signs, Slots | Twelve relative signs determine a slot. The first sign determines orientation. |
| Branch separation | Separation | Specialize the cleared differential identity. The identity and branch maps come from the written argument. |
| Population | PopulationLink | Instantiate the bound from #8419 under explicit local splitting and support assumptions. |
| Controls | Controls, controls.rs, verify_prefix.rs | Test the need for a local lift and compare two small polynomial computations. |

The [geometric derivation](DERIVATION.md) explains why the specialized form should satisfy the local hypotheses for actual curve sums. The kernel does not construct the general resultant, its local geometric splitting or the group interpretation of arbitrary user-supplied tables. [pcc:unverified]
