# Post-call host observation

This is a host observation captured during migration on 2026-12-11 UTC. It is **not** a retroactive hardware or isolation manifest for the historical solver runs.

- Host/kernel: `wrx90`, Linux `7.0.0-48-generic`, x86_64.
- CPU: AuthenticAMD, AMD Ryzen Threadripper PRO 9975WX 32-Cores, family 26, model 8, stepping 1.
- Exposure: 64 logical CPUs, 32 cores, 2 threads/core, 1 socket, 1 NUMA node (CPUs 0-63).
- Caches reported by `lscpu`: 1.5 MiB L1d, 1 MiB L1i, 32 MiB L2, 128 MiB L3.
- Memory reported by `free -h`: 91 GiB total, 8 GiB swap. Physical DIMM type, speed, and channel configuration: unknown.
- Virtualization: AMD-V supported by the CPU; container/VM status and host-neighbor isolation were not established.
- CPU/memory cgroup limits, historical affinity, page placement, throttling, and co-runners: not captured for the historical runs.

Consequences: structural DAG/clause/operation counts remain the primary historical observations. Single-run wall times and unisolated timing ratios are exploratory only. No Tier 0/Tier 1 performance classification is assigned.
