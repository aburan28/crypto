# Frozen theta tables for the round-2 native theta chain (increment 4a)

Copied byte-identical from `research/g3_affine_isogeny_20261123/formulas/`
(the model builder's tables), verified against the sources by SHA-256
(`SHA256SUMS`, checked 2026-12-09). Provenance of the originals: derived in
that study's `derive.py`/`tables.py` chain (Jacobi formulas, Riemann
relations, theta-square product identities), frozen before the census data.

| file | contents | used by |
|---|---|---|
| `prod_001000.json` | 106 theta-square product identities (`products`) + 28 index `pairs` for the fourth roots `rho_ij = (e_j - e_i)^{1/4}` | `theta_squares` (fpquartic.py:224) |
| `riemann_rel.json` | 315 Riemann relation checks on the 36 even characteristics | `individual_thetas` sign-pattern filter (fpquartic.py:243) |
| `jacobi.json` | 2016 Jacobi-formula triples (Aronhold set identification) | `aronhold_matrix` (fpquartic.py:344) |

Custody: copied into this study directory so the round-2 crate is
sparse-clone-safe (the source path is a heavy research directory that may be
off-disk in a harness checkout). All three are under the 1 MiB artifact
threshold, so they are committed directly (AGENTS.md §13).

The round-2 crate loads these at runtime (or via `include_bytes!`) and must
reproduce the study's frozen X for the p = 47 instance as the 4a acceptance
check. `[pcc:unverified]`
