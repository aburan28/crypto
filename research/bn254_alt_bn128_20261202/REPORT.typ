#set page(paper: "a4", margin: 17mm)
#set text(size: 9pt)
#set par(justify: true)
= BN254 (alt_bn128): every number in "BN254 For The Rest Of Us", checked
2026-12-02 · source: #link("https://hackmd.io/@jpw/bn254") · tools: `native/` (Rust) · [pcc:unverified]

The page describes Ethereum's BN254: the BN curve $y^2 = x^3 + 3$ with $x = 4965661367192848881$, behind the EIP-196/197 precompiles, libff `alt_bn128` and py_ecc `bn128`. The native checker recomputes every numeric claim on the page from $x$ alone and compares it with the page and with the primary sources: *43 of 44 checks pass*. The one failure is expected and is a typo on the page: it writes $V = 6x^2 + 4 + 1$, while $4p - t^2 = 3V^2$ holds for $V = 6x^2 + 4x + 1$. All of the page's numbers that use $V$ are still correct. An independent implementation, arkworks `ark-bn254`, agrees on every constant and generator (*16 of 16*). Its pairing equals this checker's optimal ate pairing raised to $k = 2x(6x^2+3x+1) mod r$, its documented final-exponentiation multiple, which is prime to $r$.

#figure(image("map.svg", width: 100%), caption: [What was checked, grouped by the page's sections, with the dependency on $x$. Counts are read from `results.json` and `cross_check_arkworks.json`.])

== Findings
- *The lab's `bn/bn254` is a different curve.* The registry entry named `bn254` (from the std-curves import) is Nogami et al.'s BN curve (ePrint 2010/429), with $p = $ `0x2523648240000001…13` and $b = 2$, not the Ethereum curve. The page warns about this mix-up (neuromancer.sk `bn/bn254`). The Ethereum curve was not in the catalogue. This PR adds it as `eip-197/alt_bn128` and keeps both entries.
- *Primality is proved, not only tested.* $p$: Brillhart-Lehmer-Selfridge 1975 Thm 5 (F \>= N^(1/3)), with $F$ = 2 · 3^2 · 13 · 29 · 67 · 229 · 311 · 983 · 11003 · 405928799 · 11465965001 (121 bits) of $p - 1$. $r$: Brillhart-Lehmer-Selfridge 1975 Thm 5 (F \>= N^(1/3)), with $F$ = 2^28 · 3^2 · 13 · 29 · 983 · 11003 · 237073 · 405928799 (110 bits). Every factor of $F$ is proved prime by deterministic Miller-Rabin below $3.3 dot 10^24$. Both values also pass BPSW.
- *Twist order and sign.* Of the six group orders of $E$ and its sextic twists over $F_(p^2)$, exactly two are divisible by $r$: $E$ itself (it contains G1) and $E'$. Three fixed points of $E'$ (with $x = k + u$) are killed by the page's order $r c_2$ and by none of the other five, so the page's "+" sign is the one forced.
- *G2 membership test.* The page's criterion $psi(P) = [6x^2]P$ accepts a cofactor-cleared point and the EIP-197 generator. It rejects three points outside G2 and a G2 point plus a nonzero point of order dividing $c_2$.
- *Pairing.* With the page's loop $6x + 2 = 29793968203157093288$ (65 bits) and its two Frobenius lines, the pairing is non-degenerate, lands in $mu_r$ and is bilinear for seeded $a, b$.

== Security statement on the page
The page says BN254 dropped from 128-bit to about 100-bit security after the Kim-Barbulescu exTNFS work (ePrint 2015/1027; zcash issue 714). This checker does not re-derive that estimate. The lab's earlier single-anchor recost, `research/lead_sweep_20261110/LEAD-TRF-pairing-target-field-recost/` [pcc:unverified], puts SexTNFS in $F_(p^12)$ at $2^99$ with memory free and at $2^123.7$ to $2^148.5$ once memory is charged ($w = 0.5, 1$). The lab's `docs/ECDLP_ATTACK_MATRIX.md` says about 110 bits. The spread shows how much these estimates depend on the cost model.

#pagebreak()
== All checks (`results.json`)
#set text(size: 7.2pt)
#table(columns: (1.15fr, 3.6fr, 0.7fr), inset: 3pt, stroke: 0.35pt + rgb("dddddd"),
  [Check], [Claim], [Result],
  [`bn.p`], [p = 36x^4+36x^3+24x^2+6x+1 at x = 4965661367192848881 equals the stated p], [PASS],
  [`bn.r`], [r = 36x^4+36x^3+18x^2+6x+1 equals the stated r], [PASS],
  [`bn.trace`], [t = 6x^2+1 and \#E(F\_p) = p + 1 - t = r], [PASS],
  [`bn.bits`], [p and r are 254-bit], [PASS],
  [`prime.p.proof`], [p is prime (proof from a partial factorisation of p - 1)], [PASS],
  [`prime.p.bpsw`], [p passes BPSW], [PASS],
  [`prime.r.proof`], [r is prime (proof from a partial factorisation of r - 1)], [PASS],
  [`prime.r.bpsw`], [r passes BPSW], [PASS],
  [`g1.on_curve`], [(1, 2) lies on y^2 = x^3 + 3], [PASS],
  [`g1.order`], [(1, 2) has order r (\[r\](1,2) = O, (1,2) != O, r prime)], [PASS],
  [`g1.cofactor`], [\#E(F\_p) = r, so G1 = E(F\_p) and no cofactor (r is the only multiple of r in the Hasse interval)], [PASS],
  [`b.one_fails`], [b = 1: G = (1, sqrt(2)) does not satisfy \[r\]G = O], [PASS],
  [`b.two_skipped`], [b = 2 is skipped by the page's rule (b + 1 = 3 must be a QR mod p)], [PASS],
  [`b.three`], [b = 3: b + 1 = 4 is a QR and G = (1, 2) satisfies \[r\]G = O], [PASS],
  [`embedding_degree`], [embedding degree k = 12 (smallest k with r | p^k - 1)], [PASS],
  [`cm.V`], [4p - t^2 = 3 V^2 with V = 6x^2 + 4x + 1 (CM discriminant -3)], [PASS],
  [`cm.V_page_typo`], [page text 'V = 6x^2 + 4 + 1' as written satisfies 4p - t^2 = 3 V^2], [FAIL (expected)],
  [`cm.j0`], [a = 0 (j = 0) and p = 1 mod 3, so E has CM by Z\[omega\] and an automorphism of order 6], [PASS],
  [`tower.beta`], [beta = -1 is a quadratic non-residue mod p (p = 3 mod 4)], [PASS],
  [`tower.xi`], [xi = 9 + u is neither a square nor a cube in F\_p^2], [PASS],
  [`tower.fp12`], [F\_p^12 = F\_p\[w\]/(w^12 - 18 w^6 + 82) is a field (Rabin: w^(p^12) = w, gcd(f, w^(p^6) - w) = gcd(f, w^(p^4) - w) = 1)], [PASS],
  [`tower.w6`], [w^6 = 9 + u under u = w^6 - 9 (the direct and tower forms agree)], [PASS],
  [`twist.b`], [E': y^2 = x^3 + 3/(9+u), and 3/(9+u) equals the stated decimal pair], [PASS],
  [`twist.order`], [\#E'(F\_p^2) = the stated 155-digit value = (p - t + 1)(p + t - 1) = r c2 (three fixed points x = k + u tested against all six twist orders)], [PASS],
  [`twist.c2`], [c2 = p + t - 1 equals the stated value], [PASS],
  [`twist.sign`], [\#E'(F\_p^2) = p^2 + p + 1 - (t^2 + 3tV)/2 (the '+' sign, V = 6x^2 + 4x + 1)], [PASS],
  [`twist.unique`], [of the six orders of E and its sextic twists over F\_p^2, exactly two are divisible by r: E itself (it contains G1) and E'], [PASS],
  [`g2.cofactor_clear`], [\[c2\]R is a nonzero point of order r on E' (deterministic R)], [PASS],
  [`twist.dtype`], [D-type untwist Psi(x', y') = (w^2 x', w^3 y') maps E' into E(F\_p^12)], [PASS],
  [`g2.lambda`], [lambda = t - 1 = 6x^2], [PASS],
  [`g2.psi_charpoly`], [psi = Psi^-1 o phi\_p o Psi (D-type: xi^((p-1)/3), xi^((p-1)/2)) maps E' to E' and satisfies psi^2 - \[t\]psi + \[p\] = 0], [PASS],
  [`g2.check_positive`], [for P in G2 (cofactor-cleared), psi(P) = \[6x^2\]P], [PASS],
  [`g2.check_negative`], [control: points of E'(F\_p^2) outside G2 fail psi(P) = \[6x^2\]P], [PASS],
  [`g2.check_negative_mixed`], [control: a G2 point plus a nonzero point of order dividing c2 fails the check], [PASS],
  [`src.eip196_p`], [EIP-196 field modulus = p(x)], [PASS],
  [`src.eip197_q`], [EIP-197 group order q = r(x)], [PASS],
  [`src.libff_x`], [libff param 0x44e992b44a6909f1 = x = 4965661367192848881], [PASS],
  [`src.libff_g2h`], [libff g2\_h(x) = 36x^4+36x^3+30x^2+6x+1 equals c2 = p + t - 1], [PASS],
  [`src.eip197_G2`], [EIP-197 G2 generator lies on E', has order r and passes psi(P) = \[6x^2\]P], [PASS],
  [`src.eip197_unique`], [c2 is prime to r, so E'(F\_p^2) has one subgroup of order r (EIP-197: 'the only group of order q')], [PASS],
  [`pairing.eip197`], [e((1,2), G2\_EIP197) != 1 and lies in mu\_r], [PASS],
  [`pairing.nondegenerate`], [optimal ate e(P, Q) != 1 for P = (1,2), Q in G2], [PASS],
  [`pairing.gt`], [e(P, Q) lies in mu\_r (e^r = 1)], [PASS],
  [`pairing.bilinear`], [e(\[a\]P, \[b\]Q) = e(P, Q)^(ab) for seeded a, b], [PASS],
)

== arkworks cross-check (`cross_check_arkworks.json`)
#table(columns: (1.15fr, 3.6fr, 0.7fr), inset: 3pt, stroke: 0.35pt + rgb("dddddd"),
  [Check], [Claim], [Result],
  [`const.p`], [ark Fq::MODULUS = p(x)], [PASS],
  [`const.r`], [ark Fr::MODULUS = r(x)], [PASS],
  [`const.x`], [ark Config::X = x, positive], [PASS],
  [`const.ate_naf`], [ark ATE\_LOOP\_COUNT (signed digits, little-endian) evaluates to 6x + 2], [PASS],
  [`const.twist_type`], [ark TWIST\_TYPE is D (the page: D-type sextic twist)], [PASS],
  [`const.b2`], [ark G2 COEFF\_B = 3/(9+u)], [PASS],
  [`const.b`], [ark G1 COEFF\_B = 3], [PASS],
  [`const.psi`], [ark TWIST\_MUL\_BY\_Q\_X, \_Y = xi^((p-1)/3), xi^((p-1)/2) (the page's psi constants)], [PASS],
  [`gen.G1`], [ark G1 generator = (1, 2)], [PASS],
  [`gen.G2`], [ark G2 generator lies on E', has order r and passes psi(P) = \[6x^2\]P], [PASS],
  [`gen.G2_is_eip197`], [ark G2 generator = the EIP-197 generator], [PASS],
  [`pairing.e(G1, G2)`], [e(G1, G2): ark-bn254 pairing = verify.rs optimal ate raised to a fixed exponent k], [PASS],
  [`pairing.e([a]G1, [b]G2)`], [e(\[a\]G1, \[b\]G2): ark-bn254 pairing = verify.rs optimal ate raised to a fixed exponent k], [PASS],
  [`pairing.same_k`], [the same k relates both cases (a fixed final-exponent multiple, not a coincidence)], [PASS],
  [`pairing.k_coprime`], [k is prime to r, so both functions are non-degenerate bilinear pairings with the same kernel], [PASS],
  [`final_exp.k`], [on arkworks' own Miller value, ark final\_exponentiation = ((p^12-1)/r power)^k with the same k], [PASS],
)

#set text(size: 9pt)
== Reproduce
`cd native && cargo run --release --bin verify -- --out ../results.json` (about 20 s) and `cargo run --release --features arkworks --bin cross-check-arkworks -- --out ../cross_check_arkworks.json`. The seeds are fixed (20261202, 20261203), and scalars are derived from them by SHA-256. Reruns write byte-identical files.
