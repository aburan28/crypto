# Native runtime for the Rust conductor experiment

The original goal remains an actually evaluated minimum80-bit prime ordinary
End-conductor crossing, explicit quotient/non-kernel images and matched endpoint
ECDLP measurements. This component restores the execution dependencies after
workspace replacement. It reports setup, not a new crossing or solver result.

The [recovered40-bit candidate](../rust-cm40-20261129/README.md) needs fresh
mathematical revalidation. Its earlier run outcome remains unknown. Checkpoint
access is still absent: no checkpoint token or AWS credentials are configured,
and the mandatory upload check fails. No curve experiment is running.

The focused Rust constructor now builds successfully. Its help and file-identity
checks pass, including rejection of an incorrect expected SHA256. This is an
installation check only; no curve has been evaluated on this replacement host.
Binary SHA256 is bc88db6f22fa9e6c29021e010eb75f805b71a5663bb81ec065bcd16ff37a43aa.
[pcc:unverified]

`focused/main.rs` includes the exact production evaluator, Montgomery arithmetic,
signals and benchmark-lock source. Its small streaming file-hash facade has the
production store's SHA256 contract. It has no ECDLP runner and is distinct from
the full `ecbench` CLI. This avoids building the full library for constructor
deployment; no change to the mathematical algorithm or runtime speed is claimed.
Build it with `build-focused.sh`; its lockfile and source/binary hashes are kept.
After run authorization/checkpoint custody is satisfied, its map entry is
`conductor-isogeny isogeny-evaluate` with the original evaluator's flags.

Debian FLINT2.9.0-5, NTL11.5.1-1+b2, GF2X1.3.0-2, MPFR development headers,
PARI/GP2.17.2 and SEA data are extracted under `/workspace/recovery-tools/native`.
Package URLs/hashes and exact build commands are retained here. The unchanged
repository C wrapper exposes FLINT/GMP primitives; rebuilt bridge SHA256 is
e649a36452f71392e94259fcd14483f6363aa46b5f6a919b4acbbcc8acb32d28.
All relocations resolve with the documented native library path; GP version/help
checks pass. These are installation checks, not a numerical test. [pcc:unverified]

The bridge's RUNPATH finds FLINT, while transitive NTL/GF2X loading also needs
`LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu`.
This exact environment and PARI's explicit `--default datadir=.../usr/share/pari`
belong in future execution receipts. Old deleted binary/library hashes do not
identify these rebuilt files. Scientific comparisons need new qualification and
matched baselines; no old timing is pooled with this setup.

`build-cli.sh` cold-builds the actual repository `ecbench` binary in release mode
with the locked canonical dependencies, Rust1.100 and one Cargo job. Its cap is
900seconds/14GiB virtual memory per process. The normal default features are kept;
the default allocator/features can differ from the old baseline. Exact compiler
outcome and final executable identity must be inspected before use. The build
does not execute candidate curves or solvers.

`build-receipts.sh` builds the recovered Rust numeric-serialization tools. The
future `source-check.sh fresh-label` refuses an existing output, an unrelated
root resume or a failed S3 checkpoint gate before any science. It then checks
executable/data hashes, serializes with Rust and calls the unchanged independent
PARI candidate checker under120seconds/12GiB with512MB stack. Nonzero exit,
nonempty stderr or missing PASS/certificate/probe refuses success; failures stay
in their fresh directory. No map or solver launches from this script. A valid
source certificate still does not supply the missing quotient or target images.
[pcc:unverified]

Before the large map, numerical qualification must also pass. The focused
manifest builds the existing Rust `conductor-qualify` runner unchanged. Its
independent reference bytes are restored by `restore-references.sh` from the
published archive with SHA256
e33b1259ac0710fb7a1b8a87bb5091a5c0b8477356276cbd489b485430eec259.
The runner has not been executed here: the required panel is18 complete cases,
470 point inputs and8 rejections, not a passing result of this runtime.
[pcc:unverified]

Run that future qualifier from `/workspace/recovery-tools/qualification-cwd`
with absolute paths to the focused constructor, native bridge, expected bridge
SHA256 and a fresh absolute output directory. The scratch tree holds only copied
input/oracle bytes; the frozen repository reference directory is unchanged.
The initial focused build's manifest is preserved in focused-build-a-source:
map only its Cargo.toml path when checking focused-pre-build.sha256. Final
focused-final-source.sha256 includes the added qualifier target and lockfile.

The full build also needs source custody beyond a sparse src checkout.
`hydrate-literal-inputs.sh` and `hydrate-module-inputs.sh` materialize missing
tracked literal includes/module files directly from HEAD, never overwriting
existing files. They are build helpers, not complete Rust parsers; the compiler
remains authoritative for generated paths and inline-module resolution. Their
receipts retain each materialized file's exact hash.

Do not execute that pipeline until the task resume and checkpoint upload are
ready. Preserve the unrelated lane's root resume in Git. The source checker,
recovered points and new executable have not received numerical qualification
on this replacement host. Full32-target measurements and80-bit crossing remain
open. No new PCC IDs are created.

Sources checked (KB unavailable; wrapper exit127): retained construction-audit,
Rust map/CM evidence and three primary publications:

- [Robert, Theorems1.2/1.3 and section5](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/polylog_isogenies.pdf):
  constructing the efficient representation still uses initial map images and
  retains a square-root rational-kernel term. This supplies no initial unknown
  quotient for the current input.
- [Yoshizumi, sections2.3 and5.4](https://globals.ieice.org/en_transactions/fundamentals/10.1587/transfun.2025CIP0022/_f):
  product-curve evaluation has a different kernel input and quadratic prime-degree
  terms. No adapter from our unevaluated descending kernel is supplied here.
- [Banegas et al., sections4/5](https://arxiv.org/pdf/2306.16072):
  differential-chain and Galois improvements concern kernel enumeration. The
  current auxiliary generator is rational, so the extension-orbit factor is1;
  this does not establish an80-bit practical runtime.

This is an applicability review, not a universal obstruction or a world-record
claim. No substitute conductor definition, smooth composite degree or supersingular
case replaces the original ordinary prime-conductor request.

The whole initial setup-log snapshot is `setup-a.tar.xz` (7140bytes, SHA256
b5a7951971dc0fa2e572c228cf7a9ab388b414d1132a431cd157268dde3fad5e).
Every extracted raw hash and the byte-identical canonical repack pass. It records
the focused installation checks, full CLI A's900second cap, B's missing-module
failure and a clearly marked in-progress prefix for C. It is not a completed C
receipt or a mathematical result. The whole snapshot naturally fits storage
policy; no S3 upload/readback is claimed. [pcc:unverified]

Changing compiler streams stay local and are excluded by the scoped gitignore.
Later completed setup evidence must use a new snapshot rather than editing the
frozen archive. All package, source, executable and archive identities remain
explicit; the current scientific obligations are unchanged.

The follow-up `setup-b.tar.xz` is the whole7160-byte setup snapshot at
2026-11-30T00:30:21Z, SHA256
f0802be02568545f23aa51ebf4983d1c115125318f7db64f0e76e87275a38494.
Extraction hashes and exact repack pass. It preserves final exits A=124,
B=101 and C=124. D has no captured final status in this snapshot; its stream
is a prefix. Both frozen capsules remain unchanged. [pcc:unverified]

`build-cli-lowopt.sh` is the explicit subsequent full-runner build configuration:
only package crypto uses optimization1/codegen-units256, while locked dependencies
retain their release profiles. The profile label is release-root-O1-cgu256.
This is a build fallback, not an observed runtime speedup. A resulting runner
must be identified and qualified separately, and its timings must not be pooled
with the old O3 instrument. The focused constructor keeps its own O3 build.
[pcc:unverified]

Final setup capsule `setup-c.tar.xz` is7196bytes, SHA256
31d40fbb2aeb95aad97b6ca0ff98f5fe661d8c02748073eaf2ecda669e27cb0c.
All extracted hashes and canonical repack pass. It captures final full-runner
exits A=124, B=101, C=124 and D=124. No full CLI was emitted within these build
budgets; neither optimization profile is described as a working ECDLP runner.
The focused O3 constructor/qualifier and receipt executables remain built.
All compiler attempts have ended and no curve experiment has run here.
[pcc:unverified]

The next runnable scientific step is numerical qualification of the focused
constructor, then independent validation of the recovered40-bit source and an
actual quotient/images attempt. That requires restored S3 checkpoint access or
an explicit owner waiver permitting Git custody for this task. The storage choice
is pending. Full-runner build work and the original80-bit endpoint measurements
remain separate open obligations; no impossibility conclusion follows from a
compiler cap.
