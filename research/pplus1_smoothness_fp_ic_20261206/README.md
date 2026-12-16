# p+1 as a source of smoothness for prime-field ECDLP index calculus

Owner request 2026-12-06. Research note `NOTE.md` (where p+1 lives, three
readings of "smoothness", Lemmas 1–3, the lab's record per reading, the census),
frozen `PROTOCOL.md` + `PROTOCOL_ERRATA.md`, exact native instrument
`native/pplus1-census` (Rust, no dependencies), records `records/` (8 census
JSON files, `SHA256SUMS`, `seed-manifest.json`, `SUMMARY.{json,md}`), figures
`figures/` (`make_figures.py`, `analyze.py`), report `REPORT.typ` / `REPORT.pdf`.

Verdict (`[pcc:unverified]`): p+1 is a representation (the norm-one torus and its
Dickson fibres), not a smoothness. No homomorphism links an ordinary prime-order
E(F_p) to any group of order p+1 (Lemma 1); the m-sum density of p+1-structured
bases is random-like in 352/353 exact cells over four primes and two seeds while
the same sets on the nodal cubic (group ≅ μ_{p+1}) collapse exactly as predicted;
the only lever left is the solving degree of the PKM Dickson tower, already
measured equal to the split tower. No speed or breakthrough claim.

Reproduce: `cd native/pplus1-census && cargo build --release && cargo test
--release`, then the commands in `PROTOCOL.md`; `python3 figures/analyze.py`;
`python3 figures/make_figures.py` (matplotlib).
