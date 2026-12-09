# What the 31-bit cold timing comparison establishes

On configuration A, the four-worker `pw4` arm had a median cold-to-rho wall-time ratio of **0.841435**. It finished ahead of the reference on 14 of 20 fixed targets. The 20 ratios ranged from **0.570368 to 1.394360**. On configuration B, the reported `sh4pw4` arm had median **4.080461**, with zero of 20 below one. These are timings from a single host. [Archived observations](raw_parallel_ab.json.gz) · [Published summary](summary_parallel_ab.json) [pcc:unverified]

## Which targets and timings are paired?

A and B use the same curve $y^2=x^3-3x+21$ on $p=2^{31}-1$, with generator $(1,327109005)$. An independent PARI point count gave $n=2147487637$. Both $p$ and $n$ are prime. A and B use disjoint sets of 20 points. The four arms within each seed use the same point. All 40 points occur in the earlier study, which generated them deterministically from the frozen seeds. Thus the experiment measures one group size on a reused target panel. [Iteration-1 targets A](../prime_ic_online_20261209/raw_online_A.jsonl) · [Iteration-1 targets B](../prime_ic_online_20261209/raw_online_B.jsonl) · [Frozen protocol](PROTOCOL.md) [pcc:unverified]

For each target and arm, the denominator is the median of the five verified rho wall times recorded in that same invocation. The summary takes the median of the 20 per-target ratios. The archive contains 160 candidate outputs and 800 reference outputs. Each target's five reference trajectories have identical iteration counts when repeated across the four arms. Those repetitions measure the same target again. The candidate's cold clock starts after curve, generator and public target construction and includes setup and final verification. Its four-worker time is compared with a serial rho clock, so the ratio describes elapsed time on the tested hardware. [Driver](run_parallel_ab.py) · [Clock boundaries](runner.rs#L1821) [pcc:unverified]

## Replay

Run `python3 verify_parallel_ab.py` in this directory. The verifier checks the frozen seed and arm coverage, the five reference repeats, all candidate outputs by forward multiplication, and the equality of every reference scalar to its coordinate-verified candidate. It recomputes all nine published statistics for each of the eight arm/configuration combinations. The input check hashes the sorted iteration-1 records `[instance,seed,p,n,a,b,gx,gy,qx,qy]` as compact JSON and compares that digest with the iteration-2 records. Raw clocks come from the original host. [Verifier](verify_parallel_ab.py) [pcc:unverified]

The protocol also calls for three additional A/A runs and a negative control. The archived 960-row file contains the paired timing panel. It includes no separately labelled outcomes for those controls. There is no S59 timing or size-scaling estimate in this panel. [Iteration-2 archive](https://github.com/isogeny-labs/crypto/tree/cf029c02b3c7d56b465484a7a4008b87aec14608/research/prime_ic_parallel_20261209)
