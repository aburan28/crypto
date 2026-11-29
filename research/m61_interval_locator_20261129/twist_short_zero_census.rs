// Exact x-only 3/4-zero-sum census on the E40 quadratic twist.
// Standalone stdlib-only port, independently replayed against the C++ census.
// Build: rustc --edition=2021 -C opt-level=3 twist_short_zero_census.rs -o /tmp/m61_twist_short_zero_census_rs
// Run:   /tmp/m61_twist_short_zero_census_rs 3500
// The deterministic output (without --bench) matches the frozen C++ X=3500/5000 outputs.

use std::env;

type U64 = u64;
const P: U64 = (1_u64 << 61) - 1;

#[inline]
fn plusp(a: U64, b: U64) -> U64 {
    let v = a + b; // both inputs < 2^61, so this cannot overflow u64
    if v >= P {
        v - P
    } else {
        v
    }
}

#[inline]
fn minusp(a: U64, b: U64) -> U64 {
    if a >= b {
        a - b
    } else {
        a + P - b
    }
}

#[inline]
fn mulp(a: U64, b: U64) -> U64 {
    let z = (a as u128) * (b as u128); // < 2^122
    let mut v = ((z & P as u128) as U64) + ((z >> 61) as U64);
    v = (v & P) + (v >> 61);
    if v >= P {
        v - P
    } else {
        v
    }
}

fn powp(mut a: U64, mut e: U64) -> U64 {
    let mut v = 1;
    while e != 0 {
        if e & 1 != 0 {
            v = mulp(v, a);
        }
        a = mulp(a, a);
        e >>= 1;
    }
    v
}

#[derive(Clone, Copy)]
struct Point {
    original_x: u16,
    twist_x: U64,
    twist_y: U64,
}

#[derive(Clone, Copy)]
struct PairRecord {
    sum_x: U64,
    i: u16,
    j: u16,
    #[allow(dead_code)] // preserved for the C++ record layout and witness provenance
    branch: u8,
}

fn parse_bound() -> usize {
    let mut args = env::args().skip(1);
    let bound = args
        .next()
        .map_or(Ok(3500), |value| value.parse::<usize>())
        .expect("bound must be an integer");
    assert!(args.next().is_none(), "expected only an optional bound");
    assert!((3..=10_000).contains(&bound), "bound outside 3..10000");
    bound
}

fn main() {
    let bound = parse_bound();
    assert_eq!(std::mem::size_of::<PairRecord>(), 16);
    let mut twist: Vec<Point> = Vec::new();
    let mut base_index = vec![-1_i32; bound];
    let mut rational = 0_usize;
    for x in 0..bound {
        let field_x = x as U64;
        let x2 = mulp(field_x, field_x);
        let x3 = mulp(x2, field_x);
        let f = plusp(minusp(x3, mulp(3, field_x)), 40);
        if f == 0 || powp(f, (P - 1) / 2) == 1 {
            rational += 1;
            continue;
        }
        let twist_f = minusp(0, f);
        let z = powp(twist_f, (P + 1) / 4);
        assert_eq!(mulp(z, z), twist_f, "bad twist square root");
        base_index[x] = twist.len() as i32;
        twist.push(Point {
            original_x: x as u16,
            twist_x: minusp(0, field_x),
            twist_y: z,
        });
    }

    let mut inv = vec![0_u64; bound];
    for d in 1..bound {
        inv[d] = powp(d as U64, P - 2);
        assert_eq!(mulp(inv[d], d as U64), 1, "bad inverse");
    }

    let n = twist.len();
    let record_count = n * n.saturating_sub(1);
    let mut records = Vec::<PairRecord>::with_capacity(record_count);
    let mut triple_hits = 0_u64;
    for i in 0..n {
        for j in (i + 1)..n {
            let a = twist[i];
            let b = twist[j];
            let d = (b.original_x - a.original_x) as usize;
            let invden = minusp(0, inv[d]); // 1/(twist_x_j - twist_x_i)
            for branch in 0..2_u8 {
                let yb = if branch == 1 {
                    minusp(0, b.twist_y)
                } else {
                    b.twist_y
                };
                let slope = mulp(minusp(yb, a.twist_y), invden);
                let sum_x = minusp(minusp(mulp(slope, slope), a.twist_x), b.twist_x);
                if sum_x == 0 || sum_x >= P - (bound as U64 - 1) {
                    let original_x = if sum_x == 0 { 0 } else { (P - sum_x) as usize };
                    let k = base_index[original_x];
                    if k >= 0 && k as usize != i && k as usize != j {
                        triple_hits += 1;
                        if triple_hits <= 3 {
                            println!(
                                "triple_witness_x {} {} {}",
                                a.original_x, b.original_x, original_x
                            );
                        }
                    }
                }
                records.push(PairRecord {
                    sum_x,
                    i: i as u16,
                    j: j as u16,
                    branch,
                });
            }
        }
    }
    assert_eq!(records.len(), record_count);
    records.sort_unstable_by_key(|record| record.sum_x);

    let mut collision_groups = 0_u64;
    let mut disjoint_collisions = 0_u64;
    let mut distinct_x = 0_u64;
    let mut begin = 0_usize;
    while begin < records.len() {
        let mut end = begin + 1;
        while end < records.len() && records[end].sum_x == records[begin].sum_x {
            end += 1;
        }
        distinct_x += 1;
        if end - begin > 1 {
            collision_groups += 1;
            for k in begin..end {
                for l in (k + 1)..end {
                    let a = records[k];
                    let b = records[l];
                    if a.i != b.i && a.i != b.j && a.j != b.i && a.j != b.j {
                        disjoint_collisions += 1;
                        if disjoint_collisions <= 3 {
                            println!(
                                "quadruple_witness_x {} {} {} {}",
                                twist[a.i as usize].original_x,
                                twist[a.j as usize].original_x,
                                twist[b.i as usize].original_x,
                                twist[b.j as usize].original_x
                            );
                        }
                    }
                }
            }
        }
        begin = end;
    }

    println!(
        "p {} bound {} rational_x {} nonliftable_x {}",
        P, bound, rational, n
    );
    println!(
        "twist_pair_x_records {} distinct_pair_x {} collision_groups {}",
        records.len(),
        distinct_x,
        collision_groups
    );
    println!(
        "distinct_x_triple_zero_hits {} disjoint_x_quadruple_zero_collisions {}",
        triple_hits, disjoint_collisions
    );
}
