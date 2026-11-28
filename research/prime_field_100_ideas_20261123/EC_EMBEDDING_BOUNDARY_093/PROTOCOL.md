# Frozen embedding-degree boundary for EC idea 93

Frozen 2026-11-28 before executing the attached source. Conductor check was clear and T-13460 claimed this unique directory. The original idea proposes moving the base E(F_p) problem through extension fields. This screen asks the necessary arithmetic question for a multiplicative-field pairing transfer: what is the least `k>0` with subgroup order `r | p^k-1`? It does not implement a new pairing or extension-field DLP. `[pcc:unverified]`

## Fixed inputs and acceptance gate

Use three public curve/subgroup records already present in this EC100 campaign, chosen before calculating embedding degrees here: (1) the prior MOV special case `E/F43: y²=x³+x`, group order 44, subgroup order 11; (2) the prospective #75/#76 `E/F10007: y²=x³+3x+6`, group/subgroup order 10039; (3) the held-out #24 `E/F40009: y²=x³+x+12`, group/subgroup order 39901. The first is a positive control; the latter two are disjoint prior measured relation workloads. No target scalar enters this screen. `[pcc:unverified]`

Python `run.py` must recount every curve order by a quadratic-character sum over all x, establish primality of r by trial division, factor r-1, reduce k from r-1 by all prime divisors using modular powers, check `p^k=1 mod r`, check `p^(k/q)≠1 mod r` for every prime q dividing k, and print the exact `bit_length(p^k)`. It must state the generic square-root iteration scale `ceil(sqrt(r))` only as a comparator, not an attack timing. GP `verify.gp` independently uses PARI `ellcard`, `isprime`, and `znorder(Mod(p,r))`; every row must match the Python result. Both exit zero, have empty stderr, and print completion sentinels. Hash source before execution, preserve stdout/stderr/exit, and hash all raw records afterward. A parser failure remains a failed attempt, with any repair frozen separately. `[pcc:unverified]`

The exact mathematical inference is limited: any nondegenerate r-torsion pairing value lives in a multiplicative group containing an element of order r, so its field must satisfy `r | p^k-1`. This necessary condition alone does not guarantee a usable pairing distortion map or efficient field DLP, and an EC subgroup embeds into E(F_(p^k)) regardless of this condition without becoming a multiplicative DLP. The bit length is a field-representation size floor for such a transfer, not a lower bound on every possible extension-field EC algorithm. `[pcc:unverified]`

Use the user's explicit bounded local checkpoint bypass; public fixed inputs and no cloud spend. Run exactly once each from the repository root:

Frozen source SHA-256 before either process: `run.py` = `7e2720ea3706e246d6c596adc9ccb524d2e77b4c8f257adce87b55c247cfa93f`; `verify.gp` = `2b0c0dccb1e75be9e01173880806c16b2df4ce9fb60c9f4fd29daed853b6ea2e`.

```
python3 research/prime_field_100_ideas_20261123/EC_EMBEDDING_BOUNDARY_093/run.py
gp -q research/prime_field_100_ideas_20261123/EC_EMBEDDING_BOUNDARY_093/verify.gp
```

Do not promote this screen to an original varying-field cascade result or a scaling claim. A next algorithm would need an explicit injective pairing or other field transfer, target-independent setup, exact finite-field DLP, and complete same-target cost against EC rho. `[pcc:unverified]`

## V1 verifier rejection and V2 freeze

The Python producer exited zero with empty stderr and completion sentinel. Its three exact results are retained in `run.stdout`. The first GP process exited zero but emitted parser/type errors in `verify.stderr`; its printed sentinel is invalid and the entire V1 verifier is rejected. This failure is preserved byte-for-byte. Before a second GP process, freeze a parser-only one-line `for` body in `verify_v2.gp`; it uses the same three constants, `ellcard`, `isprime`, `znorder`, exact field bit length and completion sentinel. The V2 run is accepted only if exit zero, stderr empty and all three result lines agree with Python. No input or claim changes. `[pcc:unverified]`

V2 source SHA-256 before execution: `2eedacde9fed8f8f6a850498deb849f0ad4c11ca1fc54e91422ba8c0608b5961`.

## Post-run exact boundary

V2 exited zero with empty stderr and three lines matching the Python producer. Independent `ellcard` agrees with direct quadratic-character point counts: orders 44, 10,039 and 39,901. Exact multiplicative orders `ord_r(p)` are respectively **2**, **3,346** and **9,975**. Their corresponding field-representation sizes `bit_length(p^k)` are **11**, **44,465** and **152,499** bits. The Python reduction checked all prime divisors of each `k`, so these are minimal embedding degrees, not merely exponents that work. GP independently returned each same order and bit length. The generic square-root iteration scales for these subgroup orders are 4, 101 and 200, respectively; they are comparison counts, not timings for this experiment. `[pcc:unverified]`

The first row is the known MOV positive control. For the two larger frozen EC100 workloads, a multiplicative r-torsion pairing transfer would require the large extension fields above. This necessary boundary makes an unqualified varying-extension cascade unpromising for these instances; it neither proves that every possible extension-field EC method fails nor prices finite-field DLP. The next proof obligation remains an explicit injective transfer and a cold same-target cost case. `[pcc:unverified]`
