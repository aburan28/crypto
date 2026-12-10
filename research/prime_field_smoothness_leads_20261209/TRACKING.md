# Tracking for the third lead batch

Umbrella proposal PR:
https://github.com/isogeny-labs/crypto/pull/7585

Every execution PR must link this umbrella PR and include its frozen inputs,
seed manifest, native source, raw outcomes, independent checks and the verdict
against `CLOSURE_EXPERIMENTS.md`.

| Lead | Protocol | Execution PR | State |
|---|---|---|---|
| dual-tangent-selector | `leads/LEAD-SMOOTH-dual-tangent-selector/PROTOCOL.md` | pending | designed, not run |
| split-cubic-coefficients | `leads/LEAD-SMOOTH-split-cubic-coefficients/PROTOCOL.md` | pending | designed, not run |
| higher-order-jets | `leads/LEAD-SMOOTH-higher-order-jets/PROTOCOL.md` | pending | designed, not run |
| drat-frat-refutation | `leads/LEAD-SMOOTH-drat-frat-refutation/PROTOCOL.md` | pending | designed, not run |
| maxsat-partial-relations | `leads/LEAD-SMOOTH-maxsat-partial-relations/PROTOCOL.md` | pending | designed, not run |
| groebner-walk | `leads/LEAD-SMOOTH-groebner-walk/PROTOCOL.md` | pending | designed, not run |
| witness-slices | `leads/LEAD-SMOOTH-witness-slices/PROTOCOL.md` | pending | designed, not run |
| additive-fft-screen | `leads/LEAD-SMOOTH-additive-fft-screen/PROTOCOL.md` | pending | designed, not run |
| zeta-subset-tables | `leads/LEAD-SMOOTH-zeta-subset-tables/PROTOCOL.md` | pending | designed, not run |
| lsh-pair-filter | `leads/LEAD-SMOOTH-lsh-pair-filter/PROTOCOL.md` | pending | designed, not run |
| mus-base-reduction | `leads/LEAD-SMOOTH-mus-base-reduction/PROTOCOL.md` | pending | designed, not run |
| carry-interval-propagation | `leads/LEAD-SMOOTH-carry-interval-propagation/PROTOCOL.md` | pending | designed, not run |

## Execution order

1. `split-cubic-coefficients`: exact identity, split-line yield and relation
   rank against Semaev and direct line enumeration.
2. `dual-tangent-selector`: selector density, planted concurrency control and
   the combined relation system's solving degree/cost.
3. `higher-order-jets`: truncated addition correctness and exceptional-chart
   controls before any solving comparison.
4. `drat-frat-refutation`: proof-production and independent-checking costs on
   proven present/absent queries.
5. Remaining leads after their native positive controls and matched baselines
   are available.

No execution PR may convert a designed protocol into a claimed result without
running and checking it.
