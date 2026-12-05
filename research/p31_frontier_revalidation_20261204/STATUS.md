# STATUS — novel subexponential ECDLP over prime fields

Goal: a *novel* 2^{o(b)} algorithm, not the 2026 Akshima et al. / LZR BTN
construction, with proof and checkable evidence.

## Established (prior work in this session)

- Published state of the art: Akshima et al., 2^{O(b/(log b)^{1/4})}, random [pcc:unverified]
  hashed factor bases + Boolean tensor contraction [Ope26 D.1]; LZR 2026/3020
  deterministic 2^{O(b/sqrt(log log b))}; Kaarelson p^{2/m+o(1)}. All
  conditional on the claimed ETH refutation, all galactic.
- The exponent 2b/(log b)^{1/4} is optimal inside the BTN model: s = Omega(mb)
  is forced by the interface, and b/m + ms/sqrt(log s) is minimised at
  m = (log b)^{1/4}.
- Verified end to end: toy index calculus (p=1009, 65537; m=2,3,4) recovers
  keys; coverage Monte Carlo matches 2/5; BTN decomposition network contracted
  and bit-fixed.

## Novel-mechanism search (all closed)

- Non-enumeration m-sum: no candidate; classical floor n^{(m-1)/m} >= n^{1/2}.
- Tree-decomposition contraction: multiplier graph width 2.17b -> 2^{Omega(b)}.
- Hash pruning: completion test = last-term probe; no early pruning.
- Sparse-algebraic bases: resultant degree 16L^2 vs L^2 enumeration.
- Shared base: 1/m! density loss (measured).
- Multi-scale/scaled intervals: special case of hashed bases (beta=0).
- Block-additions-per-vertex: degree bound gives k<1.
- Constant-hash membership: a vertex evaluates it internally; edges unchanged.
- Addition formulas: 3M+1S is near-minimal; the multiplier network is the lever.
- x-only + sign: degree bound still forces the fine-grained gadget network.
- C1 needs c1(5) < 61.4; no construction below the 550-edge multiplier known.

## Operational side result (validated, neutral)

Disjoint per-slot interval bases remove the m! penalty: p31 coverage 0.57 vs
0.135, rank/rel 1.000 vs 0.334, 5.8x fewer trials per unknown, end-to-end
recovery at p=1009/65537. At the current frontier this is neutral (relations
are 3 ms of 111 ms; the F1xF2 graph grows ~1.4x). The frontier's B is within
~3% of its build/descent optimum (B ~ 1740 vs 1536).

## Open doors (need a new idea, not a parameter)

A1. Non-enumeration m-sum over a prime-order group.
A2. Contraction theorem better than 2^{O(s/sqrt log s)}.
C1. Multiplication BTN below c1(5) = 61.4 (needs the V8x-level construction).
C3. x^k=1 exponentiation network with U=O(L) for F_p^*.
A5. Smoothness-structure doors on E(F_p) (2026-12-04, SMOOTHNESS.md /
    LEADS.md U): the CM notion is established and closed by the
    exposure-inversion theorem; remaining: the CM-decomposition search,
    lossy exposures, the height (G31-002) and isogeny (G32-002) sides --
    all subject to the nu-transparency screening rule.

## Artifacts

REPORT.md (published-algorithm verification package), LEADS.md (A-M),
NOVELTY.md (frontier), dual verification notes; scripts: toy2.sage,
toy_disjoint.sage, p31_rank.sage, p31_sweep.sage, rank_test.sage,
coverage/plain-box/multiscale/treewidth/sparse-base scripts.

## If resumed

Do not repeat the closed list. The only productive moves are A1/A2/C1/C3, each
a research problem; A5 (smoothness structures, LEADS.md U / SMOOTHNESS.md)
is closed on the CM route and gated by the nu-transparency test elsewhere;
or a Conductor-claimed structural redesign of
ic-work/crypto/research/prime31_bitmap_20261123/fic.rs (not a B tweak).

## Conductor service state (2026-12-04)

Repaired and verified: Postgres on 127.0.0.1:55432 and the control plane on [pcc:unverified]
https://127.0.0.1:8443 are running as manually started processes (launchd
spawn was failing with xpcproxy "spawn failed", and the launchd jobs are
bootout'ed so they do not fight the manual ones). conductor doctor: reachable,
database ok; conductor check on the p31 scope: Clear. The LaunchAgent plists
remain in ~/Library/LaunchAgents and should resume management at next
login/reboot. Data dir is healthy (clean recovery). The brew PostgreSQL 18 on
5432 is also healthy.

Root cause recap: wedged postmaster with orphaned backends holding SysV shm,
a hung backup pg_dump, and a stale postmaster.pid whose pid had been reused,
which made the launchd postmaster refuse to start ("lock file already exists").
Fix: stop the backup job, clear orphans/pid/shm/socket, start Postgres and
conductord manually with the plist's mesh/TLS environment.

## Launchd restoration attempt (2026-12-04, final)

Attempted to hand the services back to launchd. Result: `launchctl bootstrap`
loads the job but the process is `xpcproxy com.conductor.postgres` (pid 73210)
which hangs and never execs postgres — the same xpcproxy hang behind every
earlier "spawn failed". This is a system-level launchd/xpcproxy fault that
cannot be cleared from userspace; it requires a logout/reboot. Both Conductor
jobs are therefore bootout'ed and the services run as manual processes:

  postgres  -D ~/.conductor/postgres   (127.0.0.1:55432, accepting)
  conductord --addr 127.0.0.1:8443 ... (health 200, doctor reachable, DB ok)

At next login the LaunchAgents will load from ~/Library/LaunchAgents and, once
xpcproxy is healthy again, take over normally. No further userspace action can
restore launchd management.

## 2026-12-04 final

- Frontier is m=2 (unordered pair graph), so the m!/disjoint-band lever never
  applied to the incumbent (LEADS.md T).
- Goal runner provider (Fireworks) account suspended for billing/limit; the
  goal loop pauses on that error until billing is fixed or the runner is
  switched to another model.
- Conductor operational as manual processes; launchd needs a reboot (xpcproxy).
- No novel 2^{o(b)} mechanism found; open doors remain A1/A2/C1/C3.

## Conductor notes from the smoothness PR (2026-12-05)

- The local login cannot reach project `crypto` (404); it can reach
  `conductor`, `cryptanalysis`, `crypto-cli-audit-20261017`, `SSD990-2`.
  `conductor login --project crypto` does not help and clears the default
  project selection; restore it with `conductor login --project conductor`.
  Do not run `conductor up` against the hand-repaired stack.
- The MCP server's write calls return `401 unauthenticated`; `conductor
  check` (read-only) still works. Use the CLI for task create/claim/link.
- T-13878 (this work) is filed in project `conductor`. `docs/ACTIVE.md` is
  held by T-13871 (a conductor-repo task whose path string matches); the
  line is deferred.
- A CLI lease lapses after ten minutes without a wrapped session and the
  task returns to `ready`; re-claim before finishing.
