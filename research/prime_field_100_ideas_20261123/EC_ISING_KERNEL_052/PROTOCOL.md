# Frozen exact modular-nullspace QUBO control, item 52

Frozen 2026-11-28 before compilation or execution. Conductor check was clear and T-13426 claimed this unique directory. This is an explicit small public `E(F_p)` translation of the attachment's spin-glass modular nullspace idea, not a hardware run or a general sparse-solver claim. The source is `run.rs`, SHA-256 `9317c936529936bd6aa48cc18d3aae9b9c0c7cf4c70bf3e4179c9e20d1834cae`; independent GP verifier `verify.gp`, SHA-256 `52664dba92223aec8cbfb65443a473bf6e3c01294f6168d14c6422aad20088bb`. No outcome is admitted at this freeze. `[pcc:unverified]`

## Fixed EC input and relation matrix

Use `E/F7: y²=x³+x+6`, prime group order 11, generator `G=(1,1)`, second base point `F1=(2,3)` and coordinate target `Q=(3,1)`. The producer receives Q as a point and enumerates `(a,b)` lexicographically with `a=0..10`, `b=1..10`, accepting exact `aG+bQ=Fi+Fj` relations for `i<=j` in the two-point base. Retain the first two independent reduced coefficient rows and guard their expected values `H=[[1,-2,1],[0,-7,2]]`, where `H·[log_G F1, log_G Q,1]^T=0 mod 11`. The normalized last coordinate removes the trivial zero vector. The target/base logarithms 5/9 are used only for post-solve point checks, not row selection or optimizer proposals. All source point identities and group order must be checked. This matrix is a bounded exact EC component, not a natural large-sparse workload.

## Exact quadratic encoding and controls

Represent `x0,x1∈{0,...,10}` by separate 11-bit one-hot registers `u_i,v_i`, and quotient slacks `k1=z1−2` for two binary bits `z1∈0..3`, `k2=z2−6` for three bits `z2∈0..7`. The 27-bit quadratic energy is

`E=(x0−2x1+1−11k1)^2+(-7x1+2−11k2)^2+1000[(sum u_i−1)^2+(sum v_i−1)^2]`,

with `x0=sum i*u_i`, `x1=sum i*v_i`. Every term is nonnegative. The claimed zero energy iff normalized modular kernel condition follows from the one-hot penalties and bounded slacks; because a zero state exists, this proves global ground-energy zero without trusting an optimizer. Exhaustively enumerate all `11*11*4*8=3872` one-hot-valid states, count all zero states and the least positive energy. Independently check the EC relations, kernel and energy with GP. The producer must point-check any zero-energy scalar pair.

Run 64 frozen deterministic seeds of a constrained Metropolis control and a separate uniform-valid sampler, each with cap 256 energy evaluations/proposals. Metropolis starts in a uniformly drawn valid `(x0,x1,z1,z2)` state; each proposal changes one coordinate by ±1 modulo its range, preserving one-hot feasibility, with temperature `1+49*(255-step)/255` and standard Boltzmann acceptance. The uniform arm draws fresh valid states. Each arm stops on zero energy; report hits and total energy evaluations, including the initial Metropolis state. Both arms use xorshift64 seeds and constants in source. Direct modular elimination of the same 2x3 matrix is the exact solver control (one modular inversion), with EC point checks. No whole-target speed comparison or rho crossover is claimed from this solver-only input; relation collection and bit/constraint setup are not amortized away.

The repository checkpoint gate is unavailable because `.resume/RESUME.md` is missing; the user's earlier bounded-local bypass applies. Public fixed EC data only, no cloud spend. Compile exactly once using native Rust 2021, execute once with a 60-second cap, then run GP verifier once. Preserve separate compiler/run/verifier stdout, stderr and exit records; a failure remains in place before any separately frozen repair. Commands from repo root:

`rustc --edition=2021 -O research/prime_field_100_ideas_20261123/EC_ISING_KERNEL_052/run.rs -o /tmp/ec_ising_kernel_052_20261128.bin`

`timeout 60 /tmp/ec_ising_kernel_052_20261128.bin`

`gp -q research/prime_field_100_ideas_20261123/EC_ISING_KERNEL_052/verify.gp`

Record statuses and exact hashes. Require group/point/row/kernel checks, exactly one normalized zero state, independent verifier completion lines, and no GP error marker even if GP exits zero. The Metropolis arm is diagnostic and may fail; do not replace its seeds or schedule after seeing outcomes.

## Post-run receipt and boundary

The single Rust compile and producer run each exited zero with empty stderr. The source hash remained as frozen. The deterministic relation scan selected `(a,b)=(0,2)` with base pair `(0,1)` and `(0,7)` with `(0,0)`, giving the guarded 2×3 matrix. The 27-bit quadratic encoding had exactly one zero-energy state among 3,872 one-hot-valid states, `[x0,x1,1]=[9,5,1]`, with smallest positive valid-state energy 1. The EC point checks matched `F1=[9]G` and `Q=[5]G`. Across 64 predeclared seeds and 256-proposal caps, constrained Metropolis reached zero in 13 arms with 14,094 total energy evaluations; uniform valid-state sampling reached zero in 3 arms with 15,926 evaluations. Direct modular elimination required one inversion on this 2×3 matrix. These are counts on one fixed small public EC component, not a throughput or scaling claim. `[pcc:unverified]`

The first GP verifier process exited zero but emitted syntax errors in stderr and printed an uncomputed sentinel; it is rejected. [V2_PROTOCOL.md](V2_PROTOCOL.md) froze a parser-only repair before V2, which exited zero with empty stderr and independently checked the group order, both source EC identities, normalized kernel and the 3,872-state energy enumeration. `SHA256SUMS` SHA-256 `793826818b468fff0709230e637320419adcf8349ea91137538ce908dd162f07` covers both source files, V2 source, all compile/run/verifier stdout, stderr and exits; every entry passed a hash recheck. The failed V1 bytes remain untouched. `[pcc:unverified]`

This is a bounded execution of the named exact spin-glass ground-state translation and a constrained Metropolis search for the modular kernel. It does not show that the energy search bypasses elimination efficiently: the same-matrix Gaussian control is trivial, and relation collection, bit/constraint setup, field arithmetic, and a large sparse matrix are outside the measured search. A further result would need a frozen larger certified EC relation matrix, a same-matrix exact elimination control and a complete cold cost. `[pcc:unverified]`
