# CM pairing-friendly classification: exhaustive censuses, LMFDB cross-check, Smart lift-criterion replication

Date: 2026-12-05 (work done 2026-12-02..04). Branch
`opencode/cm-pairing-census-20261204`, PR #6904, Conductor T-13880.
Runtime: OpenCode. Companion tool and first write-up:
`examples/cm_exhaustive.rs`, `docs/ecdlp/cm-exhaustive-sweep-20261202.md`
(PRs #6707, #6884).

## Question

Two questions about elliptic curves over prime fields with complex
multiplication by a small fundamental discriminant `D`:

1. Does any CM regime (discriminant, conductor, class number, position in
   the isogeny volcano) carry an ECDLP reduction beyond the standard
   detectors: Smart (anomalous), MOV/Frey–Rück (small embedding degree),
   Pohlig–Hellman, GLV folding, isogeny transfer?
2. What is the complete population of prime-order pairing-friendly CM
   curves of small discriminant, and how does it grow with `p`?

## Sources checked

- Knowledge base (`search_knowledge`, 2026-12-05): `H-CZLIFT-889c9d`
  (record `sha256:dfb0d5377e5d714355adddc4bb3df63910ba70681fb20b28e3d72b0784a56411`,
  origin `crypto-autoresearcher:ledger/hypotheses/H-CZLIFT-889c9d.yaml` at
  `fc70d15bb6e41544c5194eae9b70e45a83f1eb2b`, status supported,
  DEC-20261023-147f9f). It states the lift-criterion rule that section 6
  replicates. The Honda–Tate/Waterhouse note
  (`sha256:665d7437cccc45d6ee0d96e61f1373ab66baf19d0925322788b1bbc6c7179545`)
  and the pairing-friendly Edwards curves paper of Arène, Lange, Naehrig and
  Ritzenthaler (`sha256:ddc7872dc1f86c7deb6ebf422123b7fe5c062e118fd8737999e46cf44a6d194e`)
  were also read; neither changes the plan below.
- Repository: `research/endosweep_20261005` and
  `research/cm_isogeny_ecdlp_ideas_200.md` in crypto-autoresearcher
  (endomorphism-based scalar-multiplication speed-ups as reported there;
  the fingerprinting backlog these tables give a baseline for). [pcc:unverified]
- Literature: Waterhouse 1969 (possible traces); Smart 1999 and
  Semaev–Satoh–Araki (anomalous curves); Miyaji–Nakabayashi–Takano 2001
  (finiteness of the k = 3 and 6 families); Barreto–Naehrig 2005 (k = 12,
  D = −3); Freeman–Scott–Teske 2010 (taxonomy); Serre–Tate (canonical
  lift); Belding 2007, section 7, as cited in `H-CZLIFT-889c9d`; Gallant,
  Lambert and Vanstone 2001 and Wiener–Zuccherato 1999 (orbit folding).

## Definitions used (method, not result)

- *Universe.* For a prime `p`, isogeny classes of curves over `F_p` are in
  bijection with traces `t` in the Hasse interval, `|t| ≤ 2√p`, with
  `p ∤ t`, plus `t = 0` (Waterhouse case (ii)(a): realizable for every
  prime). Each class carries `n = p + 1 − t` and `t² − 4p = D·f²` with `D`
  fundamental.
- *Pairing-friendly, prime order.* `n` prime and `ord_n(p) = k`. Since
  `p = n + t − 1`, `p ≡ t − 1 (mod n)`, so `n` divides `Φ_k(t − 1)`;
  write `m'·n = Φ_k(t − 1)` and `4n = (t − 2)² + |D|·f²`.
- *Pell form (k ∈ {3,4,6}, φ(k) = 2).* Eliminating `n` gives
  `X² − d·f² = N` with `X = 2At + B`, `d = 4(4 − m')m'|D|`,
  `N = B² − 4AC`, over the six nondegenerate cases `(k, m' ≤ 3)`; `m' = 4`
  is linear and `m' ≥ 5` forces `t ≤ 34`.
- *Lift criterion (from `H-CZLIFT-889c9d`).* For an anomalous `E/F_p`, a
  lift `Ê/Q_p` and a point lift `P̂`, `v_p(z([p]P̂)) ≥ 2` iff
  `v_p(j(Ê) − j_can) ≥ 2e` (`e = 3` at `j = 0`), because the
  étale-by-`μ_p` extension of `Ê[p]` splits exactly then. At `j = 0`,
  `v(Δj) = 3·v(a₄)`, so the rule reads: degenerate iff `v(a₄) ≥ 2`.

## 1. Exhaustive sweeps (`examples/cm_exhaustive.rs`, corrected)

| Universe | Classes | Runtime |
|---|---:|---:|
| All isogeny classes, p < 2^24 | 11,494,746,971 | 565 s |
| All isogeny classes, p < 2^26 | 84,600,061,497 | 6826 s |
| Small-CM universe, \|D\| ≤ 2000, p < 2^28 | 1,246,520,330 | 626 s |
| Small-CM universe, \|D\| ≤ 2000, p < 2^30 | 4,635,881,360 | 1774 s |
| Anomalous CM census, p < 2^32, \|D\| ≤ 10^6 | 1,639,722 | 12 s |

Summaries: `data/exhaustive_classes_p2p24_summary.json`,
`data/exhaustive_classes_p2p26_summary.json`,
`data/cm_universe_p2p30_d2000_perD.tsv`.

## 2. Negative result: reduction incidence does not depend on the discriminant

Per-bucket counts for p < 2^24 (primes r ≥ 4096 for the embedding degree):

| \|D_f\| | classes | smart | k ≤ 6 | k ≤ 12 | prime n |
|---:|---:|---:|---:|---:|---:|
| ≤ 8 | 7,542,771 | 1,080 | 754 | 2,224 | 211,005 |
| 9–64 | 9,101,057 | 1,128 | 956 | 2,339 | 262,822 |
| 65–512 | 29,212,576 | 4,118 | 3,259 | 7,582 | 1,359,603 |
| 513–4096 | 85,183,697 | 11,982 | 9,151 | 21,764 | 3,439,711 |
| 4097–65536 | 390,220,143 | 54,086 | 58,127 | 117,788 | 15,706,129 |
| 65537–2^20 | 1,496,134,039 | 208,692 | 287,876 | 519,007 | 62,747,953 |
| > 2^20 | 9,477,352,688 | 1,874,652 | 2,232,543 | 3,695,303 | 639,127,599 |

Rates: smart ≈ 1.4×10⁻⁴ in every bucket (≈ 7×10⁻⁵ at 2^26, which is one
anomalous class per prime among about `4√p` classes); `k ≤ 6` within
1.0–2.4×10⁻⁴, the upper end being the supersingular classes (`k = 2`,
`D_f = −p`). No discriminant bucket is enriched. The anomalous count is one
class per prime and the supersingular count is one class per prime, as the
definitions require.

Scope of this negative result: it covers the five detectors at toy sizes
(`r ≥ 4096`). It says nothing about other attack families.

## 3. Pell census, k ∈ {3,4,6} (`cm_pell_census.sage`)

35 prime-order instances with \|D\| ≤ 2000 and p < 2^64
(`data/pell_pf_census.json`; k = 3: 13, k = 4: 11, k = 6: 11). All 11
instances the sweep had flagged with r ≥ 4096 appear; the other 24 have
smaller `n` (smallest: D = −19, k = 3, p = 11). Largest per k:

| k | D | f | t | p | n |
|---:|---:|---:|---:|---:|---:|
| 3 | −163 | 97 | 2141 | 1,529,387 | 1,527,247 |
| 4 | −67 | 603 | −2849 | 8,119,651 | 8,122,501 |
| 6 | −67 | 603 | 2851 | 8,122,501 | 8,119,651 |

No instance lies between p ≈ 2^23 and 2^64. Per chain the fundamental units
are about 2^19 (D = −67), 2^32.8 (D = −163) and 2^53.2 (D = −723), which
puts the next Pell candidates at p ≈ 2^62.9 (both `p` and `n` composite
there), 2^88.2 and 2^130.3. The D = −67 and D = −723 pairs are twins: the
order of each k = 4 curve is the field size of its k = 6 curve.

## 4. φ(k) = 4 census (`cm_phi4_census.rs`)

`n` must be prime, so `n` runs over the prime factors of `Φ_k(t − 1)` with
`p = n + t − 1` in range; `4p − t² = |D|·f²` is then factored.

| Bound | \|D\| ≤ 2000: total | k = 5 | k = 8 | k = 10 | k = 12 | Runtime |
|---|---:|---:|---:|---:|---:|---:|
| p < 2^20 | 60 | 9 | 14 | 16 | 21 | < 1 s |
| p < 2^30 | 74 | 10 | 16 | 18 | 30 | 3 s |
| p < 2^32 | 76 | 10 | 16 | 18 | 32 | 507 s |
| p < 2^30, \|D\| ≤ 10^4 | 107 | 20 | 25 | 22 | 40 | 7 s |

Largest instances at p < 2^32, \|D\| ≤ 2000: k = 5, D = −691, p = 3,989,957;
k = 8, D = −67, p = 30,908,531; k = 10, D = −1243, p = 7,333,591; k = 12,
D = −3, p = 1,647,649,453. All five k = 5 instances that the sweep flagged
are recovered.

D = −3 gives 14 of the 30 k = 12 instances below 2^30. Thirteen of the
fourteen have trace `6u² + 1` (u = 1..55), which follows from
`Φ_12(6u²) = (36u⁴ + 6u² + 1)(36u⁴ − 6u² + 1)`; five lie on the
Barreto–Naehrig line `p(u) = 36u⁴ + 36u³ + 24u² + 6u + 1` (u = 1, 5, 6, 7,
20). The exception is the tiny curve p = 7, t = −5.

`m'` grows like a constant times `t²` in all four families (for example
16,230,005 for D = −691, k = 5, t = 2837), against `m' ≤ 4` for
k ∈ {3,4,6}. That is the difference between the Pell chains of section 3
and the unbounded families here.

## 5. LMFDB cross-check (`cm_lmfdb_crosscheck.py`)

Source: LMFDB `av_fq_isog`, dimension 1, snapshot 2026-10-19 from
`postgresql://devmirror.lmfdb.xyz:5432/lmfdb/public.av_fq_isog`, 6,184
rows (`data/lmfdb_av_fq_g1.json`; LMFDB data, CC BY-SA 3.0). The index is
complete for q ≤ 500; the 77 primes in (500, 1024] are absent.

- (a) For all 93 primes in 5 ≤ p ≤ 499 the number of isogeny classes equals
  `2⌊2√p⌋ + 1`, and at p = 97, 499 and 13 the trace sets agree exactly.
- (b) All 52 census instances (Pell and φ(k) = 4) with p ≤ 499 appear with
  the right trace (for example D = −67, k = 3, p = 47 as `1.47.al`).

This comparison found the trace-0 omission in the first version of
`cm_exhaustive` (PR #6884 fixes it): LMFDB listed one class more than the
tool for every p ≡ 1 (mod 4).

## 6. Replication of the lift criterion (`cm_smart_lift_valuation.sage`)

Measured `v(t(p·P̂))` for anomalous j = 0 curves, four primes
(8269, 9241, 10267, 11719), lifts `y² = x³ + a₄x + b`:

| a₄ | 0 | p | 2p | p² | 3p² | p³ | p + p² |
|---|---:|---:|---:|---:|---:|---:|---:|
| all four primes | 2 | 1 | 1 | 2 | 2 | 2 | 1 |

This is the rule of `H-CZLIFT-889c9d` with `v(Δj) = 3·v(a₄)`. Perturbing
`a₆` by `c·p` leaves valuation 2 (those curves are twists: `j` stays 0).
For the D = −19 anomalous family (p = 52369, 62819, 74219, 89153) the
naive lift gives valuation 1, as the rule predicts for `e = 1` and
`v(Δj) = 1`. Operational form used in `cm_smart_control.sage`: check that
the valuation is 1, otherwise lift with `a₄ + c·p`.

Relation to the hypothesis: same rule, primes above its toy-tier scope
(p ≤ 1373), plus the `a₄` form. Nothing here is new beyond that.

## 7. Controls

- `cm_smart_control.sage`: anomalous j = 0 (p = 18,847,627), D = −19
  (p = 118,987,619) and a generic anomalous curve (p = 8009); each log is
  recovered in 0.001–0.007 s against `√p` group operations for BSGS.
- `cm_mov_control.sage`: supersingular, k = 2, p = 67,109,323 (Weil pairing
  into `F_{p²}^*`, 4,956 field multiplications); k = 3, D = −163,
  p = 1,529,387 built by the CM method (2,148 field multiplications).
- `cm_folding_sim.py`: orbit-birthday sample counts 1312 / 895 / 651 / 528
  for m = 1 / 2 / 4 / 6, ratios 1.47 / 2.02 / 2.48 against √2 / 2 / √6.

## Limitations

- Toy sizes throughout. The sweep flags embedding degrees only for
  subgroups r ≥ 4096; the censuses in sections 3–4 have no such threshold
  but stop at 2^64 (Pell) and 2^32 (φ(k) = 4).
- The φ(k) = 4 census for p < 2^38 was started twice and stopped unfinished
  (9 h and 2 h of wall time): the 128-bit Pollard-rho probe dominates. It
  needs a fast 128-bit modular multiplication before it is worth rerunning.
- The k = 5, 8, 10, 12 families are counted, not parametrized.
- LMFDB agreement covers q ≤ 500 only.
- Section 6 replicates a supported hypothesis; it does not extend its scope
  beyond larger primes, and its own caveats (ramified lifts, cryptographic
  sizes) still apply.

## Reproduce

```sh
cd research/cm_pairing_census_20261204
rustc -O --edition 2021 cm_phi4_census.rs -o /tmp/cm_phi4_census
/tmp/cm_phi4_census --pmax 1048576 --dmax 2000 --out /tmp/a      # == data/phi4_census_p2p20_records.jsonl
/tmp/cm_phi4_census --pmax 1073741824 --dmax 2000 --out /tmp/b   # == data/phi4_census_p2p30_d2000_records.jsonl
sage cm_pell_census.sage                                         # == data/pell_pf_census.json
python3 cm_lmfdb_crosscheck.py                                   # 93/93, 52/52
python3 cm_folding_sim.py
sage cm_smart_lift_valuation.sage
sage cm_smart_control.sage
sage cm_mov_control.sage
```

Each of these was rerun from this directory on 2026-12-05 before the PR was
opened; the outputs matched the files in `data/`.
