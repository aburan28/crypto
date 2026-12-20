# cpu profile: n53-ic

- status: **ok**
- command: `research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e workflow --params /tmp/opencode/k0n53-profile.json --dir /tmp/opencode/n53-prof-run-00 --out /tmp/opencode/n53-prof-report.json --json`
- binary: `/home/adamburan/work/crypto-ic-e2e-perf-20261214/research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e` sha256 `da147db20cdab528…`
- commit: `69fd9bc414b0` (0 dirty tracked files)
- host: AMD Ryzen Threadripper PRO 9975WX 32-Cores, 8 logical CPUs, kernel 7.0.0-48-generic, PMU present, perf_event_paranoid -1
- GPU 0: NVIDIA RTX PRO 4500 Blackwell, cc 12.0, driver 580.196.07, max SM clock 3090 MHz, power limit 200.00 W
- GPU 1: NVIDIA RTX PRO 6000 Blackwell Max-Q Workstation Edition, cc 12.0, driver 580.196.07, max SM clock 3090 MHz, power limit 300.00 W
- perf: perf version 7.0.14
- isolation: none; wall 2.823 s (profiled run: not a timing measurement)
- started: 2026-12-15T18:34:52Z

## Hotspots (perf, self samples)

Event `cycles:u` (hardware), 999 Hz, call graph `fp`, 1252 samples, 0 lost events. s.e. is the binomial standard error of the share; shares within ~2 s.e. of each other are not ordered by this profile.

| # | self % | ±s.e. | samples | symbol | object |
|---|---:|---:|---:|---|---|
| 1 | 22.28 | 1.18 | 279 | `<crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::witnesses_fast_scan` | ic-77b62e9b1e |
| 2 | 10.86 | 0.88 | 136 | `<&<crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::fold_partitioned::{closure#4} as core::ops::function::FnMut<((usize, &mut [u32]),)>>::call_mut` | ic-77b62e9b1e |
| 3 | 10.3 | 0.86 | 129 | `<crypto_lib::cryptanalysis::koblitz_index_calculus::IndividualLogSolver>::solve_impl` | ic-77b62e9b1e |
| 4 | 9.74 | 0.84 | 122 | `<crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::fold_partitioned` | ic-77b62e9b1e |
| 5 | 4.31 | 0.57 | 54 | `<crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::fold_partitioned::{closure#1}::{closure#3}` | ic-77b62e9b1e |
| 6 | 3.67 | 0.53 | 46 | `0000000000000000` | [unknown] |
| 7 | 3.51 | 0.52 | 44 | `_blake3_hash_many_avx512` | ic-77b62e9b1e |
| 8 | 2.88 | 0.47 | 36 | `crypto_lib::cryptanalysis::koblitz_fast::least_rotation16_funnel_one_chain_avx512` | ic-77b62e9b1e |
| 9 | 2.16 | 0.41 | 27 | `<rayon_core::sleep::Sleep>::sleep::<<rayon_core::registry::WorkerThread>::wait_until_cold::{closure#0}>` | ic-77b62e9b1e |
| 10 | 2.08 | 0.4 | 26 | `<crypto_lib::cryptanalysis::koblitz_fast::simd512::Simd512>::kernel_fold_paired` | ic-77b62e9b1e |
| 11 | 2.08 | 0.4 | 26 | `<std::sys::sync::condvar::futex::Condvar>::wait` | ic-77b62e9b1e |
| 12 | 1.6 | 0.35 | 20 | `<crypto_lib::cryptanalysis::koblitz_fast::simd512::Simd512>::kernel_fold` | ic-77b62e9b1e |
| 13 | 1.36 | 0.33 | 17 | `<crossbeam_deque::deque::Stealer<rayon_core::job::JobRef>>::steal` | ic-77b62e9b1e |
| 14 | 1.28 | 0.32 | 16 | `<rayon_core::registry::WorkerThread>::wait_until_cold` | ic-77b62e9b1e |
| 15 | 1.04 | 0.29 | 13 | `<crypto_lib::cryptanalysis::koblitz_fast::FrobeniusCanon>::canon_in_place` | ic-77b62e9b1e |
| 16 | 1.04 | 0.29 | 13 | `<crypto_lib::cryptanalysis::koblitz_fast::simd512::Simd512>::add_many_lazy` | ic-77b62e9b1e |
| 17 | 1.04 | 0.29 | 13 | `<crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::pairs_for_key_hash` | ic-77b62e9b1e |
| 18 | 1.04 | 0.29 | 13 | `crossbeam_epoch::default::with_handle::<crossbeam_epoch::default::pin::{closure#0}, crossbeam_epoch::guard::Guard>` | ic-77b62e9b1e |
| 19 | 1.04 | 0.29 | 13 | `0x00000000001b14c7` | libc.so.6 |
| 20 | 0.8 | 0.25 | 10 | `<core::iter::adapters::map::Map<core::slice::iter::Iter<crypto_lib::binary_ecc::curve::BinaryPoint>, <crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::build_witnessed_compact_within::{closure#0}> as core::iter::traits::iterator::Iterator>::fold::<(), core::iter::traits::iterator::Iterator::for_each::call<crypto_lib::cryptanalysis::koblitz_fast::FastPoint, <alloc::vec::Vec<crypto_lib::cryptanalysis::koblitz_fast::FastPoint>>::extend_trusted<core::iter::adapters::map::Map<core::slice::iter::Iter<crypto_lib::binary_ecc::curve::BinaryPoint>, <crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::build_witnessed_compact_within::{closure#0}>>::{closure#0}>::{closure#0}>` | ic-77b62e9b1e |
| 21 | 0.8 | 0.25 | 10 | `<crypto_lib::cryptanalysis::semaev_decomp::Gf2>::inv_clmul` | ic-77b62e9b1e |
| 22 | 0.72 | 0.24 | 9 | `<crypto_lib::cryptanalysis::koblitz_fast::FrobeniusCanon>::coords16_gfni` | ic-77b62e9b1e |
| 23 | 0.64 | 0.23 | 8 | `crypto_lib::cryptanalysis::koblitz_index_calculus::projected_signed_orbit_map` | ic-77b62e9b1e |
| 24 | 0.4 | 0.18 | 5 | `<crypto_lib::cryptanalysis::koblitz_index_calculus::FrobeniusFactorBase>::m_can_decompose` | ic-77b62e9b1e |
| 25 | 0.4 | 0.18 | 5 | `<crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::compact_contains_hash` | ic-77b62e9b1e |

Flame graph: [flame.svg](flame.svg) (folded stacks in `folded.txt`).

## Files

- `command.stderr`
- `command.stdout`
- `flame.svg`
- `folded.txt`
- `hotspots.json`
- `hotspots.svg`
- `hotspots.tsv`
- `manifest.json`
- `perf.data`
- `report.txt`

Raw profiler output (perf.data, *.ncu-rep, *.nsys-rep, callgrind.out) is large: push it with `crypto store push` (AGENTS.md section 13) rather than committing it.
