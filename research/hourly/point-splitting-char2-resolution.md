# Point splitting: ordinary characteristic-two resolution census

2026-12-01. Follow-up to merged #6401 and initial #6204 (verified). Read main charter and prior result sections, including characteristic-two quotient, odd-model, resolution and extension-zeta notes. Bounded PR/file searches found #6401 but no matching follow-up.

## Proven consequence of published geometry

Let E be ordinary over F_q, q a power of 2. Let A=E x E, K=A/{1,-1}, and Y its minimal resolution, not an assumed binary S3 polynomial model. Put tau=q+1-#E(F_q).

Lazda and Skorobogatov (2023), Section 2 and Proposition 2.1, establish four geometric D4 singularities indexed equivariantly by geometric A[2], and sixteen exceptional curves indexed equivariantly by geometric A^dual[2] x A[2]. Ordinary E has two geometric 2-torsion points, both rational since Frobenius fixes the identity and hence the unique other point. The product principal polarization identifies A and its dual over F_q. All four singular points and sixteen exceptional components are therefore defined over F_q. Each D4 fiber is a tree of four smooth geometrically rational curves with three distinct transverse intersections and no triple intersections. Each component is P^1 over the finite field because a smooth projective genus-zero curve over a finite field has a rational point. Each intersection is rational because its two rational components meet at a unique geometric point.

One exceptional fiber has 4(q+1)-3=4q+1 rational points. Away from the four singular points the resolution is an isomorphism. Combining with the previous quotient census proves

    #Y(F_q)-#K(F_q)=16q,
    #Y(F_q)=(q+1)^2+tau^2+16q.

Over each F_{q^n}, let alpha,beta be elliptic Frobenius eigenvalues with alpha+beta=tau and alpha*beta=q. Expansion gives

    #Y(F_{q^n})=1+q^(2n)+20q^n+alpha^(2n)+beta^(2n).

By the formal zeta function definition,

    Z_Y(T)^(-1)=(1-T)(1-q^2 T)(1-q T)^20
                 * (1-(tau^2-2q)T+q^2 T^2).

This agrees with the exceptional cohomology contribution in Corollary 4.4 of the cited paper. It is an elementary specialization of published geometry, not a priority claim.

## Negative result

In the ordinary binary self-product k=#E(F_q)[2]=2. Applying the earlier odd-characteristic correction q*k^2 would give 4q instead of 16q, an error of 12q. Singular-point count alone does not specify the resolution correction. Supersingular binary self-products are excluded.

## Exact worked example (proof-derived, not a new executed experiment)

Reuse the ordinary teaching curve y^2+xy=x^3+1 over F2 from #6401, where the earlier orbit census found #E(F2)=4 and #K(F2)=10. Here tau=-1. The trace recurrence tau_0=2, tau_1=-1, tau_n=-tau_(n-1)-2*tau_(n-2) gives tau_2=-3 and tau_3=5.

| n | q^n | tau_n | quotient | correction | resolved |
|---:|---:|---:|---:|---:|---:|
| 1 | 2 | -1 | 10 | 32 | 42 |
| 2 | 4 | -3 | 34 | 64 | 98 |
| 3 | 8 | 5 | 106 | 128 | 234 |

The naive A1 correction predicts 18 rather than 42 at n=1. These are exact theorem-derived values, not direct enumeration of a resolved surface. No new code or experiment was run; Rust source not needed for this note.

## Literature and limitations

- Lazda and Skorobogatov, *Reduction of Kummer surfaces modulo 2 in the non-supersingular case*, March 23, 2023, https://doi.org/10.46298/epiga.2023.volume7.9657 ; https://arxiv.org/abs/2205.13831 ; author text https://www.researchgate.net/publication/369487150_Reduction_of_Kummer_surfaces_modulo_2_in_the_non-supersingular_case (Section 2, Proposition 2.1 and Corollary 4.4 checked).
- Dolgachev, *K3 surfaces of Kummer type in characteristic two*, 2024, https://doi.org/10.1112/blms.13033 (publisher introduction).
- Semaev, 2004, https://eprint.iacr.org/2004/031 (author abstract; conditional computational claim does not follow from quotient counts).
- Karabina, 2015, https://arxiv.org/abs/1504.02347 (author abstract; auxiliary-variable formulation is a separate issue).
- Zhao, *The good reduction of generalized Kummer surfaces in the non-supersingular case*, August 6, 2026, https://arxiv.org/abs/2608.06323 (abstract checked; adjacent good-reduction result, not a complexity theorem; peer review not verified).

No conjecture advanced. Binary polynomial scheme identification, supersingular resolution counts, independent global resolution enumeration and restricted point-splitting complexity remain untested. No deployed curves, real keys, solver implementation, repository CI or automatic merge.
