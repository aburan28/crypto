#set page(paper: "a4", margin: 1.5cm)
#set text(size: 9pt)
#show raw: set text(size: 8pt)
#set table(stroke: 0.4pt + luma(180), inset: 3.5pt)
#show table: set text(size: 7.5pt)

= cpu profile: n41-ic

- status: *ok*
- command: #raw("research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e workflow --params /tmp/opencode/k0n41-profile.json --dir /tmp/opencode/n41-prof-run-00 --out /tmp/opencode/n41-prof-report.json --json")
- binary: #raw("/home/adamburan/work/crypto-ic-e2e-perf-20261214/research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e") sha256 #raw("da147db20cdab528…")
- commit: #raw("d45982d2d078") (1 dirty tracked files)
- host: AMD Ryzen Threadripper PRO 9975WX 32-Cores, 8 logical CPUs, kernel 7.0.0-48-generic, PMU present, perf\_event\_paranoid -1
- GPU 0: NVIDIA RTX PRO 4500 Blackwell, cc 12.0, driver 580.196.07, max SM clock 3090 MHz, power limit 200.00 W
- GPU 1: NVIDIA RTX PRO 6000 Blackwell Max-Q Workstation Edition, cc 12.0, driver 580.196.07, max SM clock 3090 MHz, power limit 300.00 W
- perf: perf version 7.0.14
- isolation: none; wall 0.831 s (profiled run: not a timing measurement)
- started: 2026-12-15T19:33:22Z

== Hotspots (perf, self samples)

Event #raw("cycles:u") (hardware), 999 Hz, call graph #raw("fp"), 248 samples, 0 lost events. s.e. is the binomial standard error of the share; shares within \~2 s.e. of each other are not ordered by this profile.

*Fewer than 1000 samples: lengthen the run or raise \-\-freq before reading small shares.*

#table(columns: 6,
  [*\#*],  [*self %*],  [*±s.e.*],  [*samples*],  [*symbol*],  [*object*],
  [1],  [12.5],  [2.1],  [31],  [#raw("<rayon_core::sleep::Sleep>::sleep::<<rayon_core::registry::WorkerThread>::wait_until_cold::{closure#0}>")],  [ic-77b62e9b1e],
  [2],  [12.5],  [2.1],  [31],  [#raw("_blake3_hash_many_avx512")],  [ic-77b62e9b1e],
  [3],  [10.89],  [1.98],  [27],  [#raw("<std::sys::sync::condvar::futex::Condvar>::wait")],  [ic-77b62e9b1e],
  [4],  [8.06],  [1.73],  [20],  [#raw("<crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::witnesses_fast_scan")],  [ic-77b62e9b1e],
  [5],  [5.24],  [1.42],  [13],  [#raw("0000000000000000")],  [\[unknown\]],
  [6],  [2.82],  [1.05],  [7],  [#raw("<crypto_lib::cryptanalysis::koblitz_fast::simd512::Simd512>::kernel_fold")],  [ic-77b62e9b1e],
  [7],  [2.82],  [1.05],  [7],  [#raw("<rayon_core::registry::WorkerThread>::wait_until_cold")],  [ic-77b62e9b1e],
  [8],  [2.42],  [0.98],  [6],  [#raw("<&<crypto_lib::cryptanalysis::koblitz_index_calculus::PairSumTable>::fold_partitioned::{closure#4} as core::ops::function::FnMut<((usize, &mut [u32]),)>>::call_mut")],  [ic-77b62e9b1e],
  [9],  [2.42],  [0.98],  [6],  [#raw("<crossbeam_deque::deque::Stealer<rayon_core::job::JobRef>>::steal")],  [ic-77b62e9b1e],
  [10],  [2.42],  [0.98],  [6],  [#raw("<crypto_lib::cryptanalysis::semaev_decomp::Gf2>::inv_clmul")],  [ic-77b62e9b1e],
  [11],  [2.42],  [0.98],  [6],  [#raw("crypto_lib::cryptanalysis::koblitz_fast::least_rotation16_funnel_one_chain_avx512")],  [ic-77b62e9b1e],
  [12],  [2.02],  [0.89],  [5],  [#raw("<crypto_lib::cryptanalysis::koblitz_fast::simd512::Simd512>::kernel_fold_paired")],  [ic-77b62e9b1e],
  [13],  [1.21],  [0.69],  [3],  [#raw("<blake3::Hasher>::update")],  [ic-77b62e9b1e],
  [14],  [1.21],  [0.69],  [3],  [#raw("<std::sync::nonpoison::condvar::Condvar>::notify_one")],  [ic-77b62e9b1e],
  [15],  [1.21],  [0.69],  [3],  [#raw("crossbeam_epoch::default::with_handle::<crossbeam_epoch::default::pin::{closure#0}, crossbeam_epoch::guard::Guard>")],  [ic-77b62e9b1e],
  [16],  [1.21],  [0.69],  [3],  [#raw("ic::compute_binary_hash")],  [ic-77b62e9b1e],
  [17],  [1.21],  [0.69],  [3],  [#raw("read")],  [libc.so.6],
  [18],  [1.21],  [0.69],  [3],  [#raw("0x00000000000b3ddc")],  [libc.so.6],
  [19],  [1.21],  [0.69],  [3],  [#raw("0x00000000000b3df8")],  [libc.so.6],
  [20],  [0.81],  [0.57],  [2],  [#raw("<alloc::vec::Vec<u64> as alloc::vec::spec_from_iter_nested::SpecFromIterNested<u64, core::iter::adapters::map::Map<core::slice::iter::Iter<u32>, <crypto_lib::cryptanalysis::koblitz_index_calculus::RelationCollector>::aimed::{closure#1}>>>::from_iter")],  [ic-77b62e9b1e],
  [21],  [0.81],  [0.57],  [2],  [#raw("<crossbeam_deque::deque::Injector<rayon_core::job::JobRef>>::steal")],  [ic-77b62e9b1e],
  [22],  [0.81],  [0.57],  [2],  [#raw("<std::sys::sync::mutex::futex::Mutex>::lock_contended")],  [ic-77b62e9b1e],
  [23],  [0.81],  [0.57],  [2],  [#raw("<std::sys::sync::once::futex::Once>::call")],  [ic-77b62e9b1e],
  [24],  [0.81],  [0.57],  [2],  [#raw("blake3::compress_subtree_wide::<blake3::join::SerialJoin>")],  [ic-77b62e9b1e],
  [25],  [0.4],  [0.4],  [1],  [#raw("<&crypto_lib::cryptanalysis::koblitz_sparse_la::filter_relations<u64>::{closure#0} as core::ops::function::FnMut<(&crypto_lib::cryptanalysis::koblitz_sparse_la::SparseRow,)>>::call_mut")],  [ic-77b62e9b1e],
)

Flame graph: #link("flame.svg")[flame.svg] (folded stacks in #raw("folded.txt")).

== Files

- #raw("command.stderr")
- #raw("command.stdout")
- #raw("flame.svg")
- #raw("folded.txt")
- #raw("hotspots.json")
- #raw("hotspots.svg")
- #raw("hotspots.tsv")
- #raw("manifest.json")
- #raw("perf.data")
- #raw("report.txt")

Raw profiler output (perf.data, \*.ncu-rep, \*.nsys-rep, callgrind.out) is large: push it with #raw("crypto store push") (AGENTS.md section 13) rather than committing it.

== Graphs

#figure(image("hotspots.svg", width: 100%))

#figure(image("flame.svg", width: 100%))

