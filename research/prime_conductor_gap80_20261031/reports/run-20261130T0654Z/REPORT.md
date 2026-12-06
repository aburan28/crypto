# Actual42-bit forward End-conductor crossing

[pcc:unverified] Native Rust main-a evaluates prime degree3124112184107 over field48800384694425925204753139 and outputs an actual quotient with three nonkernel images. Independent PARI check-main-a passes fresh matched endpoint counts, exact subgroup order2172037831, all three scalar-image identities, ordinary discriminant and maximal/nonmaximal j checks. Ordinary-order theory gives End conductors1 and3124112184107 (42-bit prime ratio). This is a checked executable forward result, not a formal proof or world-record claim. Probe/dual and matched ECDLP/scalar panel remain pending; original80-bit minimum is unchanged.

| Quantity | Actual native/check value |
|---|---|
| Source a | 48800384694388279447304947 |
| Source b | 48800295703469310393891571 |
| Actual quotient a | 13381251106875372845017158 |
| Actual quotient b | 13962764551097964890709350 |
| Field p / bit size | 48800384694425925204753139 /86 |
| Both endpoint group orders | 48800384694422801092569035 |
| Chosen prime subgroup / bit size | 2172037831 /32 |
| Explicit checked nonkernel images | 3 |
| Kernel pairs covered | 1562056092053 |
| Baby / giant counts | 883757 /883758 |
| Norm batch / evaluations | 1 /4 |
| Inverse / GCD / fallback calls | 1 /0 /0 |
| Batch modular products / reductions | 9 /4 |

[Full native equation/images/counters](../../rust-candidate42-20261130/constructed42-result.json) · [graph](forward-crossing.svg) · [PDF](report.pdf). In particular, actual generator image is (42615265805250247096408117,30523084496762045436389952). Scalars1,836674825,2166611421 are checked on the three frozen native source points. All field values are residues modulo p. The large prime measures an endomorphism-order conductor ratio, not ECDLP subgroup bit size or unequal endpoint cardinalities.

Exact protocol: [maps.sh](../../rust-candidate42-20261130/maps.sh), [main checker](../../rust-candidate42-20261130/check-main.gp), [prerequisites](../../rust-candidate42-20261130/README.md). Native source checkpoint99012ba0e6ebd6d784ab4590c85d3b64fb448a03; checker checkpoint080bd72981. BinarySHAe33d4068ae10055fa79f1259a80eaab0756cb56a3e1c434e54f3e62bb794909f; bridgeSHA094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf. Existing Mont4/FLINT2.9 primitives, four-thread bridge configuration. Native3600s/12GiB/window-block2000000/batch64/scale2, normbatch. GP120s/512MB stack/12GiB. Fresh directories, clean/exact-published HEAD and source/native/input prerequisite hashes checked before each call. Earlier18/470/8 qualification and full33-image26-bit regression passed.

[pcc:unverified] Main UTC06:54:33–07:22:49, exit0/empty stderr. Process observations real1695.499s, user2204.405s, system89.299s; one construction run, no uncertainty estimate. These are L0 unadmitted diagnostics; no performance comparison or full bit-work accounting. Native source labels arithmetic/FFI conversion work unpriced. No other numerical job from this session overlapped the map. Independent PARI uses another arithmetic engine on the same host; it is not an external auditor. Whole-stage raw [main-a](../../rust-candidate42-20261130/main-a.tar.xz) (5636bytes,SHA3bfb78b357fea74890d1b042c55ff1f925c82549549050e0add309d270e227cf) and [check-main-a](../../rust-candidate42-20261130/check-main-a.tar.xz) retain exact argv, host, UTC, source/native/input hashes, all native phase events, exits and audit vector; extracted hashes and exact repack pass. Owner-authorized Git custody; no local S3 upload asserted.

End-order justification retains the same checked CM(-19) predicates as the40-bit example: Dpi=-19*ell², fundamental class number1, source maximal j=-884736 and target j distinct imply target conductorell, since ell is prime. References: [Galbraith, section2](https://antsmath.org/ANTSXVI/papers/Galbraith.pdf), [Galbraith–Gilchrist–Robert, section2.1](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/climbing_volcanoes.pdf), and the retained native/CM controls. KB unavailable (wrapper127), receipt in source protocol. No new PCC ID. Source native candidate JSON remains immutable/null for quotient certificate; this companion result supplies the separate actual forward evidence. Existing40-bit full endpoint and capped80-bit plots remain unchanged; this graph adds the new forward case only.
