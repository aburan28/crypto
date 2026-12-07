# Lead E design (native benchmark of the block Wiedemann matrix generator)

problem: kernel:block-wiedemann-generator
slug:    bw-generator-ntt
entry:   benchmarks/20261207-bw-generator-ntt

## What is measured
Whole-solve wall time of `kernel_vector` on ONE frozen sparse matrix over
F_(2^61-1), as a function of the matrix-generator arm. The generator is one
phase of the solve, so this is a component measurement of a phase's effect on
its own solve - NOT an ECDLP cost and NOT a leaderboard row.

## Arms (all on the identical frozen matrix and identical BwParams seeds)
1. `iterative`        - M-basis, the pre-#6893 reference arm
2. `pm-karatsuba`     - PM-basis, NTT dispatch disabled (cutoff = usize::MAX)
3. `pm-ntt`           - PM-basis with the NTT inner product (committed default)
4. `aa`               - a second execution of arm 3 under a different label,
                        for the noise floor (A/A)

Arm 2 vs 3 attributes any change to the inner product alone; arm 1 vs 3 is the
user-visible choice; arm 4 bounds the run-to-run spread so the other
differences can be read against it.

## Cells
Block sizes b in {1, 2, 4, 8} at N = 8000 (L = ceil(N/m)+ceil(N/n) = 16008,
8008, 4008, 2008). Weight 6, dead 4, seed 1 - the same frozen producer as the
#6893 PM-basis table, so the two records are comparable.

The design was frozen at b in {1, 2}, the sizes that table used. An
exploratory probe there showed the inner product making no difference at b=1
(7.40 s vs 7.39 s): at b=1 the sigma-basis is 2x1, so there is nothing for the
hoisting to amortise over, and the prototype's gain was measured at m=n=b=4.
The cell set was widened to b in {1, 2, 4, 8} BEFORE any recorded data was
taken. The probe runs are discarded and are not part of this record. b=1 is
kept deliberately: it is the cell where this change should do nothing, and a
difference there would indicate a confound rather than an effect.

## Protocol
- Arm order interleaved per repeat (1,2,3,4 then 4,3,2,1 then ...), so a
  monotone drift in machine load cannot be read as an arm effect.
- 5 repeats per (cell, arm). Report median and min-max spread, n=5.
- Every cell asserts the recovered kernel vector against the matrix and that
  the generator sigma-degree matches the iterative arm's; a cell that fails
  either is recorded and the record closed `invalid`.
- Host is a shared 4-core cloud VM: isolation is `unstated`, which the record
  carries. That is the honest tier here and it is why this cannot become a
  speed claim on its own.

## Known limitation
`benchrec.py upload` needs the `aws` CLI, which is absent in this runtime, so
the record is complete with raw-file hashes and the derived S3 URI but the raw
bytes need an upload by someone with credentials.
