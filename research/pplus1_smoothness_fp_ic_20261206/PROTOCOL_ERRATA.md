# Protocol errata (written after the data; PROTOCOL.md left as frozen)

1. **P3 bound mis-stated.** PROTOCOL.md predicts "distinct 2-sum count <= d" for a
   nodal Dickson coset arm and "<= d/2 + 1" for a nodal subgroup arm. Those are
   the bounds for an *unsigned* base. The instrument censuses the signed base
   (every lifted abscissa contributes P and -P, `signed_points_n` = 2 x lifted),
   so an m-fold sum of coset points lies in one of the m+1 cosets
   w^(m-2j) mu_d, j = 0..m, and the subgroup arm stays inside mu_d. The
   correct predictions are: coset arm, exactly (m+1) d - [m even] distinct
   nonzero sums (the subtracted 1 is the zero element, which lies in the
   coset w^0 mu_d only when m is even); subgroup arm, exactly d - 1. Every
   nodal cell in both seeds meets these corrected values exactly and passes
   the residue check (`records/SUMMARY.md`, "Nodal positive control"). The
   control's intent (torus structure visible as a collapse of the sum set by
   two orders of magnitude, z between −373 and −8.3 × 10^6 against matched random
   sets in the nodal group) holds; the wording did not. `[pcc:unverified]`
2. **Cell count.** PROTOCOL.md estimates "about 240 cells per seed" for P1; the
   instrument also adds interval arms for every structured size, giving 353
   P1 cells over both seeds (176 or 177 per seed). The multiple-comparison
   expectation at |z| > 3 is therefore about 0.95 cells over the study, not
   < 1 per seed as written; one such cell was observed (`interval_L64`,
   p = 1048681, seed ...1207, m = 2, z = -3.28, at one seed only), which is
   the case P4 says to report and not interpret.
3. **Frobenius trace field.** The first execution of the frozen commands stored
   the u64 wrap of a negative trace in the records' curve block. The records
   were discarded before any was cited, the one-line output fix was committed,
   and the same frozen commands were re-run; no censused quantity depends on
   that field.
