// Finite-horizon control on abstract labels in rank two over F_37.
// Each bit is a nonzero projective direction; states include whole menus.
use std::collections::{BTreeMap, BTreeSet};
const D: usize = 36;
const A: u128 = 16;
const SUCCESS: u64 = 1 << 40;
const TWO: u64 = 1 << 39;
type N = u128;
type Action = (usize, [u64; D]);
fn dir(x: i32, y: i32) -> u64 {
    assert!(x != 0 || y != 0);
    let k = if x == 0 {
        37
    } else {
        (0..37).find(|&k| (k * x - y).rem_euclid(37) == 0).unwrap()
    };
    1 << k
}
fn actions() -> Vec<Action> {
    let mut actions = BTreeSet::new();
    let triples: Vec<_> = (-3i32..=3)
        .flat_map(|x| (-3i32..=3).map(move |y| (x, y)))
        .filter(|(x, y)| matches!(x.abs() + y.abs(), 1 | 3))
        .collect();
    assert_eq!(triples.len(), A as usize);
    let offsets = [(0, 0), (2, 0), (1, 1), (0, -2), (-2, 2)];
    for (i, &a) in offsets.iter().enumerate() {
        for &b in &offsets[i..] {
            let height = if a == b { 1 } else { 2 };
            for width in [1, 2, 3, 4] {
                for stride in [1, 3, 5, 7, 9, 11, 13, 15] {
                    let mut menus = [0; D];
                    for j in 0..16 * height {
                        let (u, v) = if j < 16 { a } else { b };
                        let (x, y) = triples[j % 16];
                        menus[((j * stride) % (16 * height)) / width] |= dir(x + u, y + v);
                    }
                    actions.insert((height, menus));
                }
            }
        }
    }
    actions.into_iter().collect()
}
// Any third nonempty menu suffices. With two, their directions must intersect.
fn update(s: u64, m: u64) -> u64 {
    if m == 0 {
        s
    } else if s == 0 {
        m
    } else if s == TWO || s & m != 0 {
        SUCCESS
    } else {
        TWO
    }
}
fn potential(s: u64) -> N {
    // In sixteenths, G2=1, G1=25/16 and G0=41/16.
    if s == SUCCESS {
        0
    } else if s == 0 {
        41
    } else if s == TWO || s.count_ones() >= 2 {
        16
    } else {
        25
    }
}
type Table = BTreeMap<(u64, usize, usize), (N, N)>;
// Denominator D^left, padding stopped paths by arbitrary draws. Return
// optimal success mass and clipped second moment for a maximizing policy.
fn solve(
    s: u64,
    peak: usize,
    left: usize,
    cap: usize,
    actions: &[Action],
    table: &mut Table,
) -> (N, N) {
    let scale = (D as N).pow(left as u32);
    if s == SUCCESS {
        return (scale, scale * (cap - left + peak).pow(2) as N);
    }
    if let Some(&x) = table.get(&(s, peak, left)) {
        return x;
    }
    let mut best = (0, scale * cap.pow(2) as N);
    for (height, menus) in actions {
        let next = peak.max(*height);
        if next >= left {
            continue;
        }
        let (mut win, mut second) = (0, 0);
        for &m in menus {
            let x = solve(update(s, m), next, left - 1, cap, actions, table);
            win += x.0;
            second += x.1;
        }
        if win > best.0 || (win == best.0 && second < best.1) {
            best = (win, second);
        }
    }
    table.insert((s, peak, left), best);
    best
}
fn main() {
    let actions = actions();
    let mut states = BTreeSet::from([0, TWO]);
    for (_, menus) in &actions {
        states.extend(menus);
    }
    let mut checks = 0;
    for &s in &states {
        for (height, menus) in &actions {
            let loss: N = menus
                .iter()
                .map(|&m| potential(s) - potential(update(s, m)))
                .sum();
            assert!(loss <= 16 * A * (*height as N));
            checks += 1;
        }
    }
    println!("cap,actions,states,drift_checks,den,static_success,adaptive_success,adaptive_clipped_second,late_success");
    let mut strict = 0;
    for cap in 3usize..=10 {
        let scale = (D as N).pow(cap as u32);
        let (win, second) = solve(0, 0, cap, cap, &actions, &mut Table::new());
        let mut fixed = 0;
        for action in &actions {
            let value = solve(
                0,
                0,
                cap,
                cap,
                std::slice::from_ref(action),
                &mut Table::new(),
            );
            fixed = fixed.max(value.0);
        }
        assert!(fixed <= win && win <= scale);
        strict += usize::from(fixed < win);
        assert!(4 * (D as N) * 41 * win <= 16 * A * second && second <= scale * cap.pow(2) as N);
        // Late reassignment: move the address of one nonzero row to the
        // observed outcome after every draw. The second draw always wins.
        let late = scale;
        if cap == 3 {
            assert!(4 * (D as N) * 41 * late > 16 * A * 9 * scale);
            assert!(win < late);
        }
        println!(
            "{cap},{},{},{checks},{scale},{fixed},{win},{second},{late}",
            actions.len(),
            states.len()
        );
    }
    assert!(strict > 0);
}
