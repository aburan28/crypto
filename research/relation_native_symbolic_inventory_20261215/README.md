# Native symbolic-work inventory

The executed census finds repeated symbolic work in actual native certification.
For the stronger pair-graph check at n=6, 202 requests use 58 distinct monomials;
576 of 808 requested tail shifts repeat earlier support. Coefficient updates and
all proof checks still run. This supports another cache experiment; it establishes
neither runtime savings nor a lower solving degree. The original 15× objective
remains active and unachieved.

![Actual native request counts](reports/run-20261215-v2/native-repetition.png)

[Editable one-page report](reports/run-20261215-v2/report.pdf) ·
[Exact Rust analysis](CENSUS_ANALYSIS_V1.json) ·
[Public archive index](public-runtime-v1/INDEX.json) ·
[Frozen proposal and primary-source review](https://github.com/isogeny-labs/crypto/blob/e5a98f9efe4443cecc725c380586924c0f13c610/research/relation_structural_leads_20261215/README.md)

Both primes, 2147483647 and 9007199254740881, give the following counts. Within
each system/native-kind group, all 54 wire-form/kernel/checker configurations
agree. The analysis retains all 648 configurations and 12 groups.

| Native kind | n | Requests | Distinct monomials | Tail shifts requested | Tail shifts repeated |
|---|---:|---:|---:|---:|---:|
| Exhaustive | 3 | 149 | 18 | 596 | 524 |
| Exhaustive | 4 | 262 | 33 | 1048 | 916 |
| Exhaustive | 6 | 512 | 63 | 2048 | 1796 |
| Pair graph | 3 | 76 | 13 | 304 | 252 |
| Pair graph | 4 | 118 | 28 | 472 | 360 |
| Pair graph | 6 | 202 | 58 | 808 | 576 |

These count monomial/divisor/support requests inside one immutable-basis native
check. They exclude other work such as coefficient arithmetic, input/proof
construction and transport. A frequency ratio cannot serve as a runtime ratio.
The deeper internal quotient-basis/factorization proposal remains a separate,
unexecuted lead for the larger whole-call target.

## Implementation and executed scope

The default-off `relation-native-symbolic-inventory` feature observes Root's
original first-divisor selection and successful checked exponent shifts. Each
collecting closure owns thread-local state; each immutable native basis has its
own scope. It retains exact monomial keys, divisor indices, support sizes and
occurrence counts. Budget, overflow, scope-order and inconsistent-divisor issues
censor the census. It never supplies a cached reduction answer. Observation has
overhead and preserves the original deadline. The complete observer crate is at
[`crates/relation-native-symbolic-inventory`](../../crates/relation-native-symbolic-inventory).

Actual checks, kept separate:

- Nine observer-helper tests, nine caller tests and 13 parent tests pass.
- Four unchanged native suites and four frozen auditors pass. All 2344 files
  match the strongest qualified f7 control in paths, bytes and modes.
- 1296 application calls and independent parent proof replays pass, 7776 semantic
  canaries reject, and six separately executed bare/forged-profile entries refuse.
- The census executes 648 configurations, pairing 1296 inactive/collecting API
  calls, with 1296 additional Root public readbacks and 648 Tree readbacks.
- A separate Rust artifact reader replays all 648 stored proofs and checks the
  exact first-divisor/support/entry totals against native counters. It rejects
  an in-memory counter tamper. All source/data/image postguards pass.

All runs use the original two primes, n=3/4/6, seed7 LAST-star, CPU0 and one
numerical thread. No new selection seed, cloud capacity or comparative clock is
used. Every old arm, source identity, failure and proof/degree-space/augmented-PQ/
scalar gate remains retained at its previous scope. These diagnostics do not
measure regularity, solving degree or scalar recovery.

## Source and compiler context

Actual Root source is **abde73acb606dab2fc27e70a1c0bc50a6e2e6381**, based on
mathematical source **3d58bd7d64a2f8a0e45d80184556806ae0502a25** and receipt51cd.
Production496897 and strongest controlf7 stay immutable. Later main integration
is a separate source context and receives no numerical qualification here.

The complete new Root context is non-libtest opt0/CG256/LTOoff/defaultfeaturesfalse,
with frontier+p53+observer features. Existing qualified producer/checker and
other dependencies are reused read-only with literal guards; they are not newly
compiled or promoted. The full old guard closure, five Root overlays and entire
new helper are snapshotted, not extracted functions.

All 256 fresh ELF objects and full 261176476-byte metadata passed exact actual
argv, source, dependency, freshness and sampled resource checks. Ordinary rustc
archive assembly **failed** with ENOMEM at CGU193. Complete durable byte/mode
checkpoint and the established all-object GNU route precede the stated native
qualification. No ordinary Cargo, optimized/default/whole-suite or historical
profile pass is claimed.

Retained failures include the first source-copy wrapper's 8MiB metadata cap,
the first GNU preparer's missing unit-record hash field, ordinary rustc archive
failure, and first runtime-archive budget refusal. Each has its own source/version/
receipt; none was rewritten into a pass. The native supervisor's Root-command
canary is a tooling refusal, separate from the six caller entries.

## Complete custody and replay

The public runtime archive contains **14464 logical files / 2657 literal objects**,
272735240 logical bytes, including all new runtime images and every native,
transport and census file. Its 11195396 compressed bytes have SHA-256
`02764b3f1f70885b0ab60595047fed578d1b37b113d6bb4d1c1c40f42418c554`.
Every archive object/manifest and every live byte/mode passed readback. The 228
base85 parts each satisfy the repository artifact-size policy; no logical value
or cell is removed. Final packaging receipts and reports follow the immutable
executed-input snapshot as separate files.

The independent complete Root source/machine checkpoint remains local at
`/workspace/relation-native-symbolic-inventory-Root-20261215-v2/complete-source-and-machine-context.tar.xz`:
4926 files, 130812980 compressed bytes, SHA-256
`5e17ce0b97745a59f48f642e76ffffab85c706f50a2970c3fb2cebdb26feb5fc`.
It is separate from the public runtime payload. The public archive does not
pretend to include that base; its receipt and compiler guards are retained.

Restore into a fresh directory. The decoder verifies every part, object, logical
byte and mode without modifying old paths or executing an image:

```sh
python3 restore-public-v1.py public-runtime-v1/INDEX.json /dev/shm/fresh-native-inventory
```

Independently replay the restored census with the restored Rust reader:

```sh
taskset -c 0 timeout 600 prlimit --as=2147483648 --fsize=134217728 -- \
  /dev/shm/fresh-native-inventory/native-context/native-build-v2/analyze-census \
  /dev/shm/fresh-native-inventory/native-context/census-results-v1 \
  /dev/shm/fresh-native-inventory/replayed-analysis.json
```

Plans, exact compiler commands, source/image guards and failed attempts are in
the public archive's `study` tree. `CENSUS_PLAN_V1.json`, `native-census-v1.rs`
and `analyze-census-v1.rs` are also directly reviewable here. Conductor/checkpoint/
S3 access was explicitly waived; existing local storage preserves both verified
checkpoints and all old artifacts.
