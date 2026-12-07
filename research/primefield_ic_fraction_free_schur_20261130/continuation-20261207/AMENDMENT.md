# Protocol 018 Git-local chart-0 continuation amendment

Frozen: 2026-12-07T21:47:27Z, before any Protocol 018 chart-0 solver output.
Status: `[pcc:unverified]`.

## Authority and scope

The owner directed this continuation to ignore S3/object-storage transport,
run locally, retain artifacts in Git, and make routine commits and pull
requests. This amendment admits the already frozen chart-0 development gate on
the current local host. It changes custody and transport only.

The scientific inputs remain byte-identical to `SOURCE_CHART0.json`:

- cell `p=31,n=5,fresh`;
- chart 0;
- candidate and realized-support-matched random-control arms;
- two fresh invocations per arm;
- Python 3.12.14 and SymPy 1.14.0;
- 900 seconds, 4 GiB virtual address space, and one solver process per
  invocation; and
- the frozen producer, verifier, seeds, preconditioners, equations, variable
  order, recovery, and exact direct-witness comparison.

No failed arm, seed, chart, target, equation, source file, timeout, or memory
limit may be replaced. S3 and EKS are not used. Raw stdout, stderr, resource
records, commands, exit codes, verifier output, decisions, and hashes are
retained directly in Git.

## Run order and decisions

Run candidate A and B first, then random-control A and B. A timeout or failure
does not authorize a retry. The sibling A/A invocation and both matched-control
invocations remain required so that a solver failure is distinguished from a
curve-specific effect.

- `CHART0_GIT_LOCAL_EXACT`: both candidate outputs and both random-control
  outputs complete, each A/A scientific pair is byte-identical, every
  independent verification and mutation passes, and the candidate exactly
  matches the direct chart-0 witness set.
- `CHART0_GIT_LOCAL_INCOMPLETE`: at least one invocation times out, exceeds
  memory, throws, lacks the required eliminant, or emits no complete scientific
  JSON, while every completed output remains exact.
- `INVALID_EXPERIMENT`: any source mismatch, custody omission, A/A mismatch,
  accepted mutation, false chart predicate, direct-set mismatch, or witness
  replay failure.

This gate may reject or advance chart 0 under the frozen local resources. It
does not by itself qualify the complete twelve-cell/sixteen-chart Protocol 018
panel, establish a scaling slope, or imply a scalar-recovery, subexponential,
or complete-ECDLP result.

## Preflight

`preflight.json` records the source and tool hashes, host, load, memory, and
exact resource envelope observed before this amendment was committed. The six
frozen source tests passed in 12.151 seconds before any solver output existed.
