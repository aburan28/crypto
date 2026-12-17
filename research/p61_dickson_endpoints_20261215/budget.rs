// A piecewise-linear supersolution. All grid ceilings are certified separately.
use std::fs::File;
use std::io::{BufWriter, Write};
const B: usize = 486;
const A: u64 = 153_056_304;
const S: u64 = 1_000_000_000_000;
const D: u128 = 2_305_843_010_027_268_528;
const GRID: u64 = 16;
const N: usize = 2127;
const CAP: u128 = 1_321_122;
fn main() {
    let mut old = [0u64; B + 1];
    let mut now = old;
    let mut first = [0u64; N + 1];
    let mut out = BufWriter::new(File::create("grid.bin").unwrap());
    for value in &mut first[1..] {
        let mut next = now;
        for d in (0..=B).rev() {
            if now[d] >= S {
                continue;
            }
            let j = d as u64;
            let a = if j == 0 {
                0
            } else {
                A.min((2 * j + 1) * (2 * j * j + 2 * j + 3) / 3)
            };
            let (mut num, mut den) = (0u64, 1u64);
            for (i, &future) in next.iter().enumerate().skip(d + 1) {
                let k = (i - d) as u64;
                let diff = future.min(S).saturating_sub(old[d]);
                if diff * den > k * num {
                    num = diff;
                    den = k;
                }
            }
            let charge =
                a as u128 * (S - old[d]) as u128 * den as u128 + (A - a) as u128 * num as u128;
            let inc = charge.div_ceil((A * GRID * den) as u128) as u64;
            // Retain the unsaturated slope for the interval crossing one.
            next[d] = now[d] + inc;
        }
        // Only the payoff is capped. This keeps the crossing slope checkable.
        for n in next {
            out.write_all(&n.to_le_bytes()).unwrap();
        }
        old = now;
        now = next;
        *value = now[0].min(S);
    }
    out.flush().unwrap();
    assert!(N as u64 * 1000 >= 132892 * GRID);
    let mut total = 0u128;
    let den = 1000u128;
    for i in 1..=den {
        let j = (132892 * GRID as u128 * i * i).div_ceil(1000 * den * den);
        total += (S - first[j as usize]) as u128 * (den * 1000 - 378 * (2 * i - 1));
    }
    let ratio = (total + 378 * den * den * S as u128) / (1000 * den * den);
    println!("f,cap_index,cap_upper_e12,mean_ratio_e12,fixed_floor,peak_floor");
    for (f, lower) in [(1u128, 2829882u128), (2, 2001029), (4, 1414941)] {
        let j = (CAP * CAP * GRID as u128 * f * A as u128).div_ceil(4 * D);
        let floor = ratio * lower / S as u128;
        println!("{f},{j},{},{ratio},{lower},{floor}", first[j as usize]);
    }
}
