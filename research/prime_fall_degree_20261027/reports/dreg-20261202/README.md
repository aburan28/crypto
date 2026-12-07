# Degree of regularity against the first fall degree, PKM towers over F_p (Amendments 36–37, 2026-12-02)

Every number here is `[pcc:unverified]`; no pcc claim exists. The rows are in
`research/prime_fall_degree_20261027/results/A36/`. Tables and figure: `analyze.py` → `table.json`, `fig_dreg.{svg,png}`.

## Question

The owner asked whether the degree of regularity `D_reg` had been shown to equal the first fall degree for these
index-calculus systems. It had not:
- §2 of the preregistration measured only the *operational* first fall degree, and excluded the syzygy-based one;
- `D_reg` had been derived only for the raw presentation (`RESEARCH_PKM_TOWER_ORACLE.md` §3.4) and measured on one cell
  (`ic_next10_20261014/03-pkm-degree`, `m = 2`, `N = 12`).

Amendments 36 and 37 measure both on the study's own systems: same seeds, same normal-form presentation as `ffd` and `d_F`.

## Instrument

`pkm_tower_pilot --engine dreg` works with the top-degree forms `h_i` of the normal-form generators, in the graded tower ring
`R^top = F_p[y, u] / (y_j² − a_j·y_j·y_next)`. It computes three things:

- **`HF(d)`.** `HF(d) = #mon_d − dim (h)_d`, from the HKY closure of the homogeneous `h_i`.
- **`D_reg`.** The least `d` with `HF(d) = 0`. That is the Bardet–Faugère–Salvy degree of regularity, read in the tower
  ring.
- **`ffd_syz`.** The least `d` with a syzygy of the `h_i` outside the trivial ones. That is the Hodges–Petit–Schlather and
  Caminata–Gorla first fall degree. Trivial means:
  - **K:** the Koszul syzygies;
  - **K+:** the Koszul syzygies together with `h_i e_i` whenever `h_i² = 0`.

Registered checks, both passed:
- trivial-syzygy rank `≤ dim Syz_d` on all 54 rows;
- `HF(d)` equals the square-free count below the least generator degree, on all 54 rows.

## Results

Lower medians of two draws per cell.

| ladder | `t` | `N` | `D_reg` | `ffd_syz` (K = K+) | `ffd` operational (recorded) | `d_F = D` (recorded) |
|---|---|--:|---|--:|--:|--:|
| Kummer `m = 2` | 2–7 | 4–14 | **3, 5, 7, 9, 11, 13** (`= N − 1`, every draw) | 4 | 4 | 4, 4, 4, 4, 5, 5 |
| | 8–10 | 16–20 | `> 14` (cap) | 4 | 4 | 5, 5, 6 |
| | 11 | 22 | `> 10` (column limit) | 4 | 4 | 6 |
| isogeny `m = 2` (`p = 786433`) | 2–7 | 4–14 | **4, 6, 8, 10, 12, 14** (`= N`) | 5 | 5 | — |
| | 8 | 16 | `> 14` | 5 | 5 | — |
| Kummer `m = 3` | 2, 3 | 6, 9 | **none**: `HF` stalls at 24 and 192 | 4 | 4 | 5, 6 |
| | 4, 5 | 12, 15 | `> 14` (`HF` 1536 and 12406 at 14, still falling) | 4 | 4 | 6, 7 |
| Kummer `m = 4` | 2 | 8 | **none**: `HF` stalls at 576 | 4 | 4 | 6 |
| | 3, 4 | 12, 16 | `> 14` | 4 | 4 | 7, 7 |
| Kummer `m = 5` | 2, 3 | 10, 15 | **none**: `HF` rising at 14 and 12 | 4 | 4 | 6, 8 |
| Kummer `m = 6` | 2 | 12 | **none**: `HF` rising at 13 | 4 | 4 | 7 |

Kummer `m = 2, t = 12` did not run. The pilot stops a ladder after a cell whose draws are all censored, and `t = 11` was.
The two isogeny `t = 2` rows produced at `P1` before the correction (Amendment 37) are kept in
`results/A36/isogeny-m2-P1-t2-excluded.jsonl.txt` and enter no rule.

![D_reg, ffd and d_F](fig_dreg.png)

## Readings (rules of Amendment 36)

- **H-REG.**
  - Kummer `m = 2` reads **"neither"**: `D_reg = N − 1`, never equal to `ffd = 4` or to `d_F`.
  - Isogeny `m = 2` reads **"neither"**: `D_reg = N`, never equal to `ffd = 5`.
  - Kummer `m = 3–6` read **"no D_reg"** wherever the cell completed. The top ideal is positive-dimensional at infinity,
    and its Hilbert function stalls or grows.
- **H-SYZ.** `ffd_syz = ffd` (operational) on **54 of 54 draws**, under both K and K+. The two first-fall-degree definitions
  agree on every cell.
- **The owner's question.** **"Not equal"** on every ladder. The degree of regularity is not the first fall degree here:
  - at `m = 2` it is `N − 1` or `N`, linear in the number of unknowns, while the first fall degree is a constant 4 or 5;
  - at `m ≥ 3` the degree of regularity does not exist.

## What this means

- The three degrees separate:
  - **`ffd = 4` (5 on the isogeny tower)** is a constant, and both definitions give it;
  - **`d_F = D`, the degree that sets the cost**, grows slowly: one step per four tower levels at `m = 2`;
  - **`D_reg`** grows linearly in `N` at `m = 2` and does not exist at `m ≥ 3`.
- Neither textbook proxy predicts the solving degree:
  - the first-fall-degree assumption (`D ≈ ffd`) underestimates it, and the gap grows (H-FFD already read "fails");
  - the degree of regularity overestimates it by a gap linear in `N`, or is undefined.
- So for these systems, a cost estimate built on either `ffd` or `D_reg` is wrong. Only the measured `d_F` (equivalently `D`)
  is a valid input.
- This agrees with the raw-presentation result of `RESEARCH_PKM_TOWER_ORACLE.md` §3.4 and extends it to the normal-form
  presentation and to the whole ladder.
- It does not say why `d_F` grows as it does. A proof of a `t`-growing lower bound remains open.

## Caveats

- One prime per arm and two draws per cell.
- `D_reg` is the top-part Hilbert regularity of *this* presentation. A different presentation, such as the raw one or one
  with added variables, has a different top part.
- "Trivial syzygy" follows K and K+ as registered. They gave the same value on every cell.
- `D_reg` bounds are cut off at `--hky-cmax 14` or at `max_cols 2·10⁶`.
- The Kummer `m = 2` rows were produced before an `eprintln`-only debug hook was added to the example. That hook changes no
  arithmetic. `binary.sha256` is the build that produced the remaining rows.
