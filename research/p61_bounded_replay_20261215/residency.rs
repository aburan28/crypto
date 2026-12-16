// Opt-in Linux storage check. No group operations, clocks or external input.
use std::{env, fs, hint::black_box};
const GIB: usize = 1 << 30;
const PAGE: usize = 4096;
const STRIDE: usize = PAGE / 8;

fn kib(path: &str, field: &str) -> usize {
    let body = fs::read_to_string(path).unwrap();
    let mut values = body.lines().find_map(|line| line.strip_prefix(field))
        .expect("missing memory field").split_ascii_whitespace();
    let n = values.next().unwrap().parse::<usize>().unwrap();
    assert_eq!(values.next(), Some("kB"));
    n * 1024
}

fn available() -> usize {
    let read = |name: &str| fs::read_to_string(format!("/sys/fs/cgroup/memory.{name}"))
        .unwrap().trim().to_string();
    let host = kib("/proc/meminfo", "MemAvailable:");
    let limit = read("max");
    if limit == "max" { return host; }
    host.min(limit.parse::<usize>().unwrap().saturating_sub(read("current").parse().unwrap()))
}

fn check(phase: &str, bytes: usize) {
    assert!(bytes <= 14*GIB && bytes % PAGE == 0);
    let pages = bytes / PAGE;
    let before = available();
    assert!(before >= bytes + GIB, "insufficient free memory for {phase}");
    let mut arena = vec![0u64; bytes/8];
    let mut min_free = before;
    for i in 0..pages {
        if i % 16384 == 0 {
            let free = available();
            min_free = min_free.min(free);
            assert!(free >= bytes - i*PAGE + GIB, "memory pressure at page {i}");
        }
        let marker = 1 + i as u64;
        arena[i*STRIDE] = marker;
        arena[(i+1)*STRIDE-1] = !marker;
    }
    let arena = black_box(arena);
    let mut sum = 0u64;
    for i in (0..pages).rev() {
        let marker = arena[i*STRIDE];
        assert_eq!(marker, 1 + i as u64);
        assert_eq!(arena[(i+1)*STRIDE-1], !marker);
        sum += marker;
    }
    assert_eq!(sum, pages as u64 * (pages as u64 + 1) / 2);
    let rollup = "/proc/self/smaps_rollup";
    let rss = kib(rollup, "Rss:");
    let anon = kib(rollup, "Anonymous:");
    let swap = kib(rollup, "Swap:");
    min_free = min_free.min(available());
    println!("{phase},{bytes},{pages},{sum},{rss},{anon},{swap},{before},{min_free}");
    assert!(min_free >= GIB && rss >= bytes && anon >= bytes && swap == 0);
    drop(black_box(arena));
}

fn main() {
    assert_eq!(env::args().nth(1).as_deref(), Some("--check-full-allocation"));
    assert_eq!(kib("/proc/self/smaps", "KernelPageSize:"), PAGE);
    let table = include_str!("memory.csv").lines().last().unwrap();
    let row: Vec<usize> = table.split(',').map(|v| v.parse().unwrap()).collect();
    assert_eq!(row[0], 1<<27);
    assert_eq!(row[7], row[1]+row[2]+row[3]+row[6]);
    assert_eq!(row[8], row[2]+row[3]+row[4]+row[6]);
    assert_eq!(row[9], (9usize*6515057421).div_ceil(PAGE*8)*PAGE + row[4]+row[5]+row[6]+32*row[0]);
    assert_eq!(Some(&row[10]), row[7..10].iter().max());
    println!("phase,pool_bytes,pages,marker_sum,rss_bytes,anonymous_bytes,swap_bytes,before_free_bytes,min_sampled_free_bytes");
    for (phase, &bytes) in ["build", "merge", "online"].iter().zip(&row[7..10]) {
        check(phase, bytes);
    }
}
