# P-192 DP rho parallel wall time: Iso Lab L2 replication (amendment v5)

Frozen 2026-12-04, before any Iso Lab data exist. It extends the workspace study
`docs/notes/p192-protocol-rerun-20261125/` (amendment v4, merged in
isogeny-labs/workspace#203). v4 measured on an L0 host: a 4-vCPU KVM cloud VM that was
idle but not isolated, with no isolab run. No v4 number changes here.

## Question

Do the v4 parallel wall-time results hold on an isolated Iso Lab L2 worker? They are:
- speedup S_m = wall(1 worker process) / wall(m processes), for m in {2, 4};
- the A/A noise floor;
- the machine scaling ceiling;
- the post-hoc decomposition S = m·W·B·P.

This is a measurement replication, not a new claim. Gate C1 (the P-192 isogeny/CM
speedup claim) stays **NOT ESTABLISHED** whatever happens here, because the gate
counts group operations and this run changes none of them.

## Instrument and inputs (byte-identical to workspace `main` 66aa953b2)

`study/` holds copies of these files, and `study.sha256` pins them:
- the v4 seed manifest `dp_parallel_manifest.json` (sha256 `de264960…`; master seed
  `e58196c128157028077bc3a2f619b368`, 13 replicates, rungs n = 877 and 28/36/40 bits,
  m ∈ {1, 2, 4});
- the run, replay, analysis and post-hoc scripts;
- the ledger fixture `deg513_ledger.json`;
- the four L0 result files, kept for the cross-host comparison only.

`build-bundle` refuses to build if any pin differs. The study script runs **unchanged**.
Its `host.isolation` string is therefore frozen text ("L0 …") and is wrong for this run.
`environment-start.json` and `environment-end.json` record where it actually ran.

Runtime: `python:3.13.18-slim` pinned by digest. The hash-locked `requirements.lock`
supplies cypari2 2.2.9, with its bundled PARI 2.19.1, and awscli. These are the
Python, cypari2 and PARI versions of the L0 run.

Because the manifest and seeds are the same, the workload is **identical** to L0: the same
curves, targets, multipliers, start points and arm order. Every isolab row is therefore paired
with its L0 row.

## Execution (`.github/workflows/p192-dp-wall.yml`, dispatch from `main` only)

**The Job.** One `isolab.eks.command-request/v1` Job:
- `isolation_profile: l2`, which means pool `cpu-l2-spot`, CPU isolation v6 and the
  measurement toleration;
- `c8a.2xlarge`, which has one thread per core;
- `cpu: 4`, with requests equal to limits (Guaranteed QoS, the same 4 CPUs as L0), and
  `memory: 4Gi`;
- `seconds: 1800`, `retries: 0`, launched once.

**Inside the pod**, `run` executes these stages, each with its own wall limit:
1. the frozen study;
2. the frozen representative replay of replicate 0;
3. the frozen analysis;
4. the post-hoc decomposition.

It then uploads everything with SHA256SUMS.

**Off the worker**, `verify-artifacts` runs in the same image and:
- re-checks every hash;
- re-runs the analysis and the post-hoc decomposition, which must be byte-identical;
- checks the cross-host invariants below;
- writes `comparison.json`, which is descriptive.

**L2 admission.** As in `lfd-pf-coupled-divisors`, the submitted Job manifest is read
back. It must show the `cpu-l2-spot` node selector, CPU isolation v6, the `l2`
toleration, the instance type, and requests equal to limits at 4 CPU and 4Gi. Command
Jobs have **no native L2 gate or A/A admission** in the harness. Admission is therefore
the manifest read-back plus the study's own A/A arm (prediction P3) and scaling probe.
This gap is stated, not hidden.

**Budget.** The owner allowed **USD 5.00 in total**, counting every attempt including
failures. Before spending, the workflow requires live budget receipts showing at least
USD 5.00 of headroom, and a pool check for 4 CPU / 4Gi on `cpu-l2-spot`. It is
dispatched once. A failed or ambiguous attempt is not retried without a new owner
decision.

## Integrity requirements (any failure means no measurement is reported)

- I1. All 325 rows are verified, and every ladder log equals its committed secret.
- I2. The replay reports `all_as_declared`: the serial arm is bitwise equal, and the
  parallel arms recover the same verified k.
- I3. Cross-host, against L0: the rungs and secret commitments are identical, and every
  recovered k equals L0's. Every serial `inproc` / `inproc_neg` row has the same
  `ops_total` and `k`, bitwise (the same arithmetic, PARI version and seeds).
- I4. The analysis and post-hoc re-runs are byte-identical off the worker.

## Predictions (frozen; scored after the run, with no edits)

- **P1, ceiling.** The machine scaling-probe ceiling at p = 4 is **≥ 3.28**, the L0
  value. Isolated whole cores should not scale worse than shared vCPUs.
- **P2, n = 877.** The 4-worker arm is slower than the in-process serial walk, with
  speedup vs inproc < 1 at both plain and negation. Spawn and IPC still dominate a
  sub-millisecond solve.
- **P3, A/A.** At 36 and 40 bits, the geometric mean of wall(proc1b)/wall(proc1a) has a
  95% CI inside [0.95, 1.05].
- **P4, work-normalised.** At 40 bits, the post-hoc work-normalised S₄ = 4·B·P lies in
  **[3.0, 4.0]**, and its CI overlaps L0's [3.43, 3.65].
- **P5, raw speedup.** At 40 bits, the raw S₄ CI overlaps L0's [3.49, 6.02]. Raw S₄ carries
  the collision-draw factor W. The parallel arms race on the DP store, so W is drawn
  afresh and need not match L0 run for run.
- **P6, the rounds-proxy gap closes with size.** At 4 workers, measured ÷ proxy increases
  from 28 to 40 bits, as on L0 (0.76 → 0.92 → 0.97).

A prediction that fails is reported as failed, with the measured value. Post-hoc
explanations are labelled exploratory, as in v4.

## Outputs

The S3 payload goes to `runs/<job>/<pod-uid>/`. GitHub keeps a 30-day evidence artifact
holding the receipts, payload and verification. The workspace PR then lands four things:
- the payload copy;
- the P1–P6 scoring against `comparison.json`;
- a report, graph and PDF (`research-visuals`);
- a results-index record linking to this protocol.
