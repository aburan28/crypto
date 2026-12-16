# Public five-sum panel protocol

Study **p61-dickson-signs-20261215**, v1. One held-out replicate, **0**, in the fixed public synthetic domain **icv1-fp61-tm813574577-a3b71255**, no training or pilot panel. This is a support-size test. No external target, challenge, key, timing, algorithm race, ledger update or S3 object. Follow isogeny-labs/experiment-seeds/v1. Both native evaluations use the same public panel, counts and hashes. [pcc:unverified]

## Fixed distribution

Take the P-61 field $p=2^{61}-1$. Use the public ordered set of 486 increasing abscissae from the Dickson audit, lifting each with $y=(x^3-3x+B)^{(p+1)/4}$, $B=$ 0x54aa66b458b77ec. The earlier source files are pinned in **FROZEN**. The multiplicity study rules out nontrivial collisions with zero through length six. Evaluate only sums of five letters from distinct axes. Discard the ordinate.

- Read the two disjoint coefficient blocks in **seeds.hex**, in order. For batch 0 take 24 coefficients, for batch 1 take 64. Evaluate the polynomial with these coefficients in ascending powers at the integers $0$ through $2^{25}-1$ in the field. Keep its representative $v$ in $[0,p)$.
- Take the four low bits as a mask and replace $v$ by its quotient by 16. For $j=0,1,2,3,4$ take the next digit modulo $486-j$ then divide by $486-j$, discarding any final quotient. Choose the digit's zero-based rank among unused axes, in increasing order, removing it immediately. Use the first lift unchanged and negate lift $j$ for $j>0$ when mask bit $j-1$ is set. No claim of uniformity over sums is needed.
- Sort both abscissa streams separately including repeats. Hash concatenated unsigned 64-bit big-endian encodings by SHA-256. Report each size, size less distinct count, and the number of positions in batch 1 with a value in batch 0. Count every such position once, regardless of multiplicity in batch 0. Set overlap to zero on batch 0.

## Decision frozen before outcomes

The null hypothesis is at most **1,500,000,000,000** possible abscissae. Reject only if the first batch has at most **512** repetitions and at most **410** positions in the second batch overlap the first. No selection among panels, data-dependent sample sizes, seed changes, replacement on a negative outcome or additional tests for the same null. One fixed pass. Require the independent checkers to agree exactly on both statistics and hashes. This test uses a probability bound conditional on independent uniform field coefficients. A replay of the same bytes is not a new statistical replicate. [pcc:unverified]

## Seed custody and replay

The public 5632-bit raw master in **master.hex** is the first 704-byte public panel generated for this protocol by `openssl rand -hex 704` using OpenSSL 3.5.7 with the system random source. The only random event is that explicit generation. Preserve the exact bytes. Split by fixed bit offsets without stretching or hashing. Assign bytes 0 through 191 to **study/0/P61/dictionary** and bytes 192 through 703 to **study/0/P61/probe**. These are the only two ordered streams. Interpret each 8-byte word big-endian, keep the low 61 bits and reject the value $p$. If a word is rejected, stop and record the incomplete panel. No replacement. Verify the two vectors and their stream names are different. Do not require distinct individual coefficients or a nonzero leading coefficient. Save all coefficients in **seeds.hex** as 16 hex digits per line. No PRNG in either replay, no seed changes, no external data. [pcc:unverified]

The panel, manifest and protocol are pinned with SHA-256 and a Git commit before any outcome. Run the Rust and C++20 checkers serially, one thread each, in the local offline workspace. Use rustc 2021 edition with optimization and overflow checks, and g++ with -O3 and warnings as errors. Cap each executable at 180 seconds and 2 GiB address space. No time reading enters the output. Restart an interrupted deterministic checker at index zero with the same frozen bytes. Report failures or mismatches. The executable sources and compiler commands will be included with the saved result. [pcc:unverified]
