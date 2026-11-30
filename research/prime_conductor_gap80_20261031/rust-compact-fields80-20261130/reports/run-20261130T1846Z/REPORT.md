# Field244: full matched endpoint panel completed

All 32 synthetic targets complete six measured rounds plus warmup on source E, compact C via its explicit projection, and projected-generator E control. Independent GP passes 6175 endpoint checks (1372 recovered logs, 4704 scalar-batch outputs, 686 IC calls) and 1601 compact root/norm/projection checks. Rust analysis confirms 6762 rows, 672 solver and 1568 scalar paired cores, 301056 scalar calls and 100352 actual compact lifts including warmup.

| Method | Source E cold median ms | Compact C cold median ms | Projected E control median ms | Recovered per arm |
|---|---:|---:|---:|---:|
| Negation rho |347.1217065|361.6350335|333.8858090|192/192|
| BSGS |623.0167285|653.9402885|632.6670965|192/192|
| Bounded generic signed-two-sum IC |2607.9001720|2633.7898470|2615.5619815|0/192|

These are descriptive L0 cold intervals, n=192 measured calls per arm/method, with native Rust quartiles in the [three-page report](report.pdf). No confidence interval, independent-sample assumption, admitted clock, speed ratio or causal conductor effect is asserted. IC keeps B32/cap10000, including every unsuccessful attempt. Field width is 244 bits, fixed prime isogeny parameter ell604462909808096348171963 has 80 bits, and subgroup q2489023279 has 32 bits.

The scalar table and figure cover all seven values, with 192 measured batches per arm/scalar and 64 actual scalar calls per batch. Every compact repetition performs its own canonical lift. All core arithmetic runs on source E; compact context/membership, projection, recovery and lifts are charged separately. Compact and projected-generator control have identical deterministic non-clock core outputs/counters. Input read, fixture creation, serialization/teardown and external GP replay are excluded; counters overlap and remain unpriced.

This is one fresh native process, source3176682355 and unchanged qualified binarydfb8b6f0, actual18:47:46Z--19:37:35Z. Its explicitly published outer cap was3600s/4GiB, GP180s each. Native, both GP stages and wrapper exit0 with empty stage stderr. Launcher wall2992.026s includes external replay. Losing the tool session handle did not interrupt the OS process chain; no duplicate run or retained prefix was used.

Whole completed raw399796B SHA1f12539c31a38575c5d7df9f9ed2613bb3512d4e038e95377be4be3c1833facf and native analysis7680B SHA99b49247a335b6fd4425738ff466fe121cf67a13e2b202ad6f8b1dee8cdad1ac pass every internal member hash and exact deterministic repack. [Exact evidence](endpoint-evidence.json) and [native statistics](analysis.json) retain provenance. Owner-authorized whole Git custody; no S3 upload or full-root CI-green claim. All older source/preparation/qualification failures and censored records remain unchanged.

The original field161 and pooled field239 panels are separately preserved. These three fields share the same32 scalar answers; they are not96 independent unknown scalar values. The [global compact quotient/dual/End argument](../../../rust-compact-global-certificate-20261130/REPORT.md) still awaits independent mathematical review, and conventional actual80 target Weierstrass coefficients remain uncomputed. Canonical completed conventional crossing/endpoints remains44 bits; the original80-bit goal stays active. [pcc:unverified]

Sources checked (KB unavailable: no loaded MCP, prior wrapper127): existing fixed80 qualification and original endpoint artifacts; [Donnelly2003, §2.2 pp32--34](https://openscholar.uga.edu/record/12128/files/donnelly_stephen_r_200308_phd.pdf), directly read from the primary PDF, for dual Pic0/Kummer function-field description over an arbitrary field; [Sutherland, §§2.7--2.9/Theorem7](https://arxiv.org/pdf/1208.5370) for the prime-degree order alternatives and horizontal ideal kernels. These support the existing proof steps after checked instance identification; reading them is not independent instance sign-off. Number-field Selmer algorithms are not used as finite-field ECDLP solvers. No novelty, formalization or world-record claim.
