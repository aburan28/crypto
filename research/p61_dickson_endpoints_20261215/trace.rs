// Tiny centered fourth moments over F_17. Sum over every weight vector
// directly, then independently sum the subset expansion of each cycle.
const P: i32 = 17;
type Row = [i32; 4];
fn add(v: Row, u: Row, z: Row) -> Row {
    std::array::from_fn(|i| v[i] - u[i] + z[i])
}
fn norm(x: Row) -> i32 {
    x.iter().map(|a| a.abs()).sum()
}
fn support(x: Row) -> u32 {
    x.iter().fold(0, |s, &a| s * 2 + u32::from(a != 0))
}

// Rank and consistency of the selected equations row.weight = level.
fn solve(rows: &[Row; 4], mask: usize, level: i32) -> (i32, bool) {
    let mut basis = [[0; 5]; 4];
    let (mut rank, mut ok) = (0, true);
    for (i, row) in rows.iter().enumerate() {
        if mask >> i & 1 == 0 {
            continue;
        }
        let mut x = [level; 5];
        x[..4].copy_from_slice(row);
        for j in 0..4 {
            if x[j] == 0 {
                continue;
            }
            let p = basis[j];
            if p[j] == 0 {
                basis[j] = x;
                rank += 1;
                break;
            }
            x = std::array::from_fn(|k| (p[j] * x[k] - x[j] * p[k]).rem_euclid(P));
        }
        ok &= x[..4] != [0; 4] || x[4] == 0;
    }
    (rank, ok)
}

fn check(name: &str, v: &[Row], labels: &[Row], level: i32) {
    let n = v.len();
    let graph = n > 1;
    let mut entries = vec![Vec::new(); n * n];
    for (i, &a) in v.iter().enumerate() {
        for (j, &b) in v.iter().enumerate() {
            for &z in labels {
                if graph {
                    assert_eq!((norm(a), norm(b), norm(z)), (4, 4, 6));
                    if norm(add(a, [0; 4], z)) != 10 || norm(add(b, z, [0; 4])) != 10 {
                        continue;
                    }
                } else {
                    assert_eq!(norm(z), 8);
                }
                let row = add(a, b, z);
                assert_eq!(support(row) & support(z), support(z));
                entries[i * n + j].push((z, row));
            }
        }
    }
    // Matrix entries use 17*[equality]-1, with no normalization.
    let mut direct = 0i64;
    let mut m = vec![0i64; n * n];
    for mut code in 0..P.pow(4) {
        let w: Row = std::array::from_fn(|_| {
            let a = code % P;
            code /= P;
            a
        });
        for (cell, edges) in m.iter_mut().zip(&entries) {
            *cell = edges
                .iter()
                .map(|(_, x)| {
                    let dot = (0..4).map(|i| w[i] * x[i]).sum::<i32>();
                    i64::from(P * i32::from(dot.rem_euclid(P) == level) - 1)
                })
                .sum();
        }
        for i in 0..n {
            for j in 0..n {
                assert_eq!(m[i * n + j], m[j * n + i]);
                direct += (0..n)
                    .map(|k| m[i * n + k] * m[k * n + j])
                    .sum::<i64>()
                    .pow(2);
            }
        }
    }
    let (mut cycles, mut cancelled, mut fresh, mut total) = (0, 0, 0, 0i64);
    for mut path in 0..n.pow(4) {
        let a: [usize; 4] = std::array::from_fn(|_| {
            let i = path % n;
            path /= n;
            i
        });
        let lists: [_; 4] = std::array::from_fn(|i| &entries[a[i] * n + a[(i + 1) % 4]]);
        for mut code in 0..lists.iter().map(|l| l.len()).product::<usize>() {
            let steps = lists.map(|l| {
                let e = l[code % l.len()];
                code /= l.len();
                e
            });
            let rows = steps.map(|(_, x)| x);
            let mut moment = 0i64;
            let mut ranks = [0; 16];
            for (s, r) in ranks.iter_mut().enumerate() {
                let (d, ok) = solve(&rows, s, level);
                *r = d;
                if ok {
                    let k = s.count_ones();
                    moment += (-1i64).pow(4 - k) * i64::from(P).pow(4 + k - d as u32);
                }
            }
            let t = ranks[15];
            cycles += 1;
            total += moment;
            // Four scaled factors and four unnormalized weight coordinates.
            assert!(moment.abs() <= 16 * i64::from(P).pow(8 - t as u32));
            let coloop = (0..4).any(|i| ranks[15 ^ (1 << i)] < t);
            if coloop {
                assert_eq!(moment, 0);
                cancelled += 1;
            }
            let mut seen = support(v[a[0]]);
            let first = seen.count_ones() as i32;
            let mut new_z = 0;
            for i in 0..4 {
                let z = support(steps[i].0);
                let u = support(v[a[(i + 1) % 4]]);
                let new = (z | u) & !seen;
                if ranks[(2 << i) - 1] == ranks[(1 << i) - 1] {
                    assert_eq!(new, 0);
                }
                assert_eq!(support(rows[i]) & new, new);
                new_z |= z & !seen;
                seen |= new;
            }
            if coloop {
                continue;
            }
            let axes = seen.count_ones() as i32;
            if graph {
                let loss = 10 * t - (axes - first);
                let h = new_z.count_ones() as i32;
                fresh += h;
                for j in 0..4 {
                    if new_z >> j & 1 != 0 {
                        assert!(rows.iter().filter(|&&r| support(r) >> j & 1 != 0).count() >= 2);
                    }
                }
                assert!(6 * t - loss <= h && h <= loss + 10 * (4 - t));
            } else {
                assert!(axes <= 8 * t && axes <= 16);
            }
        }
    }
    assert!(0 < cancelled && cancelled < cycles && (!graph || fresh > 0));
    assert_eq!(direct, total);
    println!("{name},{level},{cycles},{cancelled},{fresh},{direct},{total}");
}

fn main() {
    let trace = (0i32..=48)
        .map(|t| {
            let loss = (8 * t - 5 * 48).max(0);
            assert!(6 * t - loss <= loss + 10 * (48 - t));
            4 + 10 * t - loss - 7 * t
        })
        .max()
        .unwrap();
    let fiber = (0i32..=16).map(|t| (8 * t).min(64) - 7 * t).max().unwrap();
    assert_eq!((trace, fiber), (94, 8));
    // Without the second norm-ten condition a repeat of 6e1 may
    // introduce e2 in the next vertex even though rank does not rise.
    let (a, b, z) = ([4, 0, 0, 0], [0, 4, 0, 0], [2, 4, 0, 0]);
    assert_eq!(norm(add(a, [0; 4], z)), 10);
    assert_eq!(norm(add(b, z, [0; 4])), 2);
    assert_eq!(add(a, b, z), [6, 0, 0, 0]);
    assert_ne!(support(b) & !support(a), 0);
    println!("test,level,terms,with_coloop,fresh_z_noncoloop,direct_sum,expanded_sum");
    check(
        "trace",
        &[a, b, [0, 0, 4, 0]],
        &[
            [0, 0, 0, 6],
            [0, 0, 0, -6],
            [6, 0, 0, 0],
            [-6, 0, 0, 0],
            [0, 0, 3, 3],
            [0, 0, -3, -3],
            [5, 1, 0, 0],
            [-5, -1, 0, 0],
        ],
        0,
    );
    let forms = [
        [8, 0, 0, 0],
        [-8, 0, 0, 0],
        [0, 8, 0, 0],
        [4, 4, 0, 0],
        [0, 0, 7, 1],
        [0, 0, 1, 7],
    ];
    for level in [0, 1] {
        check("fiber", &[[0; 4]], &forms, level);
    }
}
