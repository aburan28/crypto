# Frozen backend dependency correction

[pcc:unverified] First build-a fails with Cargo101 because f13 isolation.rs declares the out-of-line module isolation/checked.rs, which the administrative materializer omitted. Full failed compiler output/archive is retained before this correction. No arithmetic body, scalar method, fixture or acceptance predicate is changed.

The v2 copier includes that exact f13 Git blob and uses a fresh immutable source root wide-backend-f13-v2. The v2 gate binds the original source manifest plus the added wrappers/copier. Build-v2.sh b uses fresh target/generated snapshot directories; qualify-v2.sh a will pin that actual binary only after a successful published build receipt. Existing build-a and original source/manifests remain unchanged. The nested-module scan found only this out-of-line declaration in the original direct sources. No new build or mathematical qualification result yet.
