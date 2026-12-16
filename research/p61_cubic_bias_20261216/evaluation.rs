// Independent reconstruction of controls.csv by evaluation and direct derivatives.
// rustc --edition=2021 -D warnings -C overflow-checks=yes evaluation.rs -o /tmp/evaluation
// /tmp/evaluation | cmp - controls.csv
type Int = i64;
type Cubic = (Int, Int, Int); // X^3 + c X^2 + b X + a, stored as (a,b,c).
const WIDTH: usize = 35;
const N: usize = 108;

fn sign(p: Int, x: Int) -> Int {
    let mut value = 1;
    for _ in 0..(p - 1) / 2 {
        value = value * x % p;
    }
    match value {
        0 | 1 => value,
        _ => {
            assert_eq!(value, p - 1);
            -1
        }
    }
}

fn value(p: Int, (a, b, c): Cubic, x: Int) -> Int {
    (x * x * x + c * x * x + b * x + a).rem_euclid(p)
}

// Evaluate each of the three polynomial constraints at 35 distinct field
// elements. Their degrees are < 35, so evaluation preserves the rank.
// The formulas are obtained by differentiating f^e X^i twice, multiplying
// by f^k and removing f^e symbolically. They work even where f vanishes.
fn rank(p: Int, f: Cubic, class: Int) -> usize {
    assert!(p > WIDTH as Int);
    let (_, b, c) = f;
    let mut matrix = [[0; N]; 3 * WIDTH];
    for (x, rows) in matrix.chunks_exact_mut(3).enumerate() {
        let t = x as Int;
        let z = value(p, f, t);
        let w = (3 * t * t + 2 * c * t + b).rem_euclid(p);
        let u = (6 * t + 2 * c).rem_euclid(p);
        let mut powers = [1; 27];
        for i in 1..27 {
            powers[i] = powers[i - 1] * t % p;
        }
        for (group, (e, s)) in [(0, 1), ((p - 1) / 2, class)].into_iter().enumerate() {
            for i in 0..27 {
                let y = powers[i];
                let dy = if i > 0 { i as Int * powers[i - 1] } else { 0 };
                let ddy = if i > 1 {
                    (i * (i - 1)) as Int * powers[i - 2]
                } else {
                    0
                };
                let first = z * dy + e * w * y;
                let second = z * z * ddy + 2 * e * z * w * dy + e * (z * u + (e - 1) * w * w) * y;
                for j in 0..2 {
                    let k = group * 54 + 2 * i + j;
                    let scale = s * powers[j];
                    for (r, v) in [y, first, second].into_iter().enumerate() {
                        rows[r][k] = (v * scale).rem_euclid(p);
                    }
                }
            }
        }
    }
    // Reduce each incoming row modulo a basis. No matrix inversion or
    // normalization of a pivot is required.
    let mut basis: [Option<[Int; N]>; N] = [None; N];
    for mut row in matrix {
        for j in 0..N {
            if row[j] == 0 {
                continue;
            }
            if let Some(other) = &basis[j] {
                let a = row[j];
                for k in j..N {
                    row[k] = (other[j] * row[k] - a * other[k]).rem_euclid(p);
                }
            } else {
                basis[j] = Some(row);
                break;
            }
        }
    }
    basis.iter().flatten().count()
}

fn cubics(p: Int, all: bool) -> Vec<Cubic> {
    if all {
        let mut v = Vec::new();
        for a in 0..p {
            for b in 0..p {
                for c in 0..p {
                    v.push((a, b, c));
                }
            }
        }
        return v;
    }
    let r = (1..p).find(|&n| sign(p, n) == -1).unwrap();
    let b = (1..p)
        .find(|&n| (0..p).all(|x| value(p, (n, 1, 0), x) != 0))
        .unwrap();
    vec![(0, 0, 0), (0, 0, -1), (0, -1, 0), (0, -r, 0), (b, 1, 0)]
}

fn main() {
    println!(
        "p,mode,cubics,repeated,irreducible,plus,minus,zeros,max_abs_sum,systems,min_rank,max_rank"
    );
    for p in [7, 11, 13, 17, 19, 23, 29, 59, 61, 101, 127, 257] {
        let all = p < 59;
        let mode = if all { "all" } else { "sample" };
        let mut counts = [0; 3];
        let mut repeated = 0;
        let mut irreducible = 0;
        let mut bias = 0;
        let mut ranks = Vec::new();
        let values = cubics(p, all);
        for &f in &values {
            let (a, b, c) = f;
            let disc =
                c * c * b * b - 4 * b.pow(3) - 4 * c.pow(3) * a - 27 * a * a + 18 * c * b * a;
            if disc % p == 0 {
                repeated += 1;
            }
            let chars: Vec<_> = (0..p).map(|x| sign(p, value(p, f, x))).collect();
            if !chars.contains(&0) {
                irreducible += 1;
            }
            bias = bias.max(chars.iter().sum::<Int>().abs());
            for ch in chars {
                counts[(ch + 1) as usize] += 1;
            }
            if !all {
                for s in [1, -1] {
                    ranks.push(rank(p, f, s));
                }
            }
        }
        ranks.sort_unstable();
        if !all {
            assert_eq!(ranks, [82, 82, 84, 84, 86, 86, 86, 86, 86, 86]);
        }
        let [minus, zeros, plus] = counts;
        println!(
            "{p},{mode},{},{repeated},{irreducible},{plus},{minus},{zeros},{bias},{},{},{}",
            values.len(),
            ranks.len(),
            ranks.first().unwrap_or(&0),
            ranks.last().unwrap_or(&0)
        );
    }
}
