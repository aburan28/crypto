# One-sided signed-ordinate cubic lift: chart and cost result

Producer result, 2026-11-29. The deterministic protocol is in `PROTOCOL.md`; no F4 call or rank panel was run for this candidate. [pcc:unverified]

## Exact charts

For `E:y²=f(x)=x³+ax+b`, finite `U=(u,v)` and first leaf `P=(x,y)`, the second leaf's abscissa `z=x(U−P)` satisfies

`v²=f(u),  y²=f(x),  (u−x)²(z+u+x)=(v+y)²`.

On `u≠x` these three cubics determine exactly the rational abscissa of `U−P`. The cubic is **not** an equivalent equation on the whole affine space. When `u=x,y=−v`, its last equation is `0=0` for every `z`. For `v≠0` the actual second leaf is `2U`, and the unique finite abscissa satisfies `4v²z=(3u²+a)²−8uv²`. For `v=0`, `U−P=O` and no finite second leaf exists. When `u=x,y=v,v≠0`, the cubic is inconsistent, matching `U−P=O`. At output `U=O`, the separate valid chart is `z=x`, with opposite signs on the two leaves. An F4 implementation must use a nonzero inverse or saturation on the generic chart and separate collision and identity branches; a denominator-cleared cubic alone generates false relations. [pcc:unverified]

The exhaustive public-toy checker on `E/F_101:y²=x³+2x+3` evaluated all 911,525 finite `(U,P,z)` triples and all 9,595 identity-output `(P,z)` pairs. There are 95 finite curve points, including `T=(-1,0)`. The exact charted predicate matched elliptic group law on every triple: 8,930 true finite triples, zero false negatives. The raw cubic admitted 9,501 false triples, of which 9,400 came from the 94 non-2-torsion `P=−U` collisions and 101 from `U=P=T`. All 94 finite duplication collisions satisfied the tangent formula. The checker has zero random streams; these are self-checks, not independent verification. [pcc:unverified]

## Solver and cold-cost gate

The existing balanced `m=4` system has two free intermediate abscissas and two projective chart selectors. Lifting **one** pair on its finite open chart adds `v`, `y`, and an inverse `h` with `(u−x)h=1`: five free variables, the native `MAX_FREE=5`. The lifted pair uses three degree-three equations and one degree-two inverse equation. The other pair retains its total-degree-six `S3` link; the finite terminal `S3` has degree four in the two intermediates. Both pair links lifted with their inverse variables would require eight free variables; even omitting the inverses leaves six. The identity and collision branches need further systems or a proven complete addition law with its own exceptional handling. This is an equation-degree change, not a reduction of the relation variety or an F4-completion result. [pcc:unverified]

The current cold pipeline explicitly constructs its factor base and point/column indices on every attempt. For a conventional `m=4` base of `B≈p^(1/4)` coordinates, that construction alone takes `Ω(B)=Ω(p^(1/4))` operations and storage; for example, `bits_factor_base` materializes `2^t` coordinates and `abscissa_factor_base` iterates them (`src/cryptanalysis/ic_framework/pkm_semaev.rs`). Therefore this *specific implementation* cannot meet a `p^{o(1)}` cold per-attempt target by changing only the pair equation. An implicit base representation and a solver bound for the full charted system would be required before a scaled F4/rank screen could answer the user's stated goal. The protocol's admission gate is not met, so no solver timing or rank claim is made. [pcc:unverified]

Sources checked: prior PDP geometry, balanced and pair-lift reports in this repository; Petit–Kosters–Messeng, PKC 2016 §§2–3, https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf; Joye, *Complete Addition Formulæ for Elliptic Curves*, https://marcjoye.github.io/techreps/complete.pdf. The KB wrapper was unavailable (`research-kb: no executable found`); no KB MCP tool was loaded. No novelty claim is made. [pcc:unverified]
