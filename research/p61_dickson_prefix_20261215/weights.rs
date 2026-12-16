// Exhaustive signed lattice walk control. Letter 2i is +e_i and 2i+1 is -e_i.
// After pruning the first mask, W_j and M_j are zero by convention for j <= k.
use std::collections::BTreeSet;

type Net = [i8; 4];
type Visits = [[i64; 8]; 6];

// Return W_j(a) and M_j independently. The sorted list t represents the
// prefix net, with repeated signed coordinates kept and cancellations gone.
fn weights(q: i64, k: usize, t: &[usize], mask: u16, j: usize, a: usize) -> (i64, i64) {
    let m = i64::from(mask.count_ones());
    let d = |x: usize| i64::from((mask >> x) & 1);
    let eq = |x: usize| i64::from(a == x);
    let off = |x: usize| i64::from(a / 2 != x / 2);
    match (j, k) {
        (1, 0) => (d(a), m),
        (3, 0) => ((q - 3) * d(a) + m - d(a ^ 1), 2 * (q - 2) * m),
        (3, 1) | (5, 3) if t.len() == 1 => (m * eq(t[0]) + d(a), 2 * m),
        (3, 2) | (5, 4) => {
            // A final unit requires a two-unit net and one cancellation.
            if t.len() != 2 {
                return (0, 0);
            }
            let (x, y) = (t[0], t[1]);
            let u = d(y ^ 1);
            let v = if x == y { 0 } else { d(x ^ 1) };
            (u * eq(x) + v * eq(y), u + v)
        }
        (5, 0) => {
            let same = 3 * (q - 2).pow(2) * d(a) + (q - 2) * d(a ^ 1);
            let other = 7 * (q - 3) * (m - d(a) - d(a ^ 1));
            (same + other, m * (q - 2) * (10 * q - 26))
        }
        (5, 1) => {
            let x = t[0];
            let w = 4 * m + (3 * (q - 2) - 4) * (m * eq(x) + d(a)) - 3 * (m * eq(x ^ 1) + d(a ^ 1));
            (w, m * (10 * q - 26))
        }
        (5, 2) => {
            let (x, y) = (t[0], t[1]);
            let cancel = d(x ^ 1) + d(y ^ 1);
            let repeat = d(x) + d(y);
            let other = m - cancel - repeat;
            let unit = |z| (q - 2) * eq(z) + off(z);
            let w = d(x ^ 1) * unit(y)
                + d(y ^ 1) * unit(x)
                + d(x) * (2 * eq(x) + eq(y))
                + d(y) * (eq(x) + 2 * eq(y))
                + 2 * other * (eq(x) + eq(y))
                + 2 * d(a) * off(x) * off(y);
            (w, 2 * (q - 2) * cancel + 3 * repeat + 6 * other)
        }
        (5, 3) => {
            // Cancel one distinct unit, then keep one of the other two.
            assert_eq!(t.len(), 3);
            let (mut w, mut total) = (0, 0);
            for i in 0..3 {
                if i > 0 && t[i] == t[i - 1] {
                    continue;
                }
                let (x, y) = (t[(i + 1) % 3], t[(i + 2) % 3]);
                w += d(t[i] ^ 1) * i64::from(a == x || a == y);
                total += d(t[i] ^ 1) * (1 + i64::from(x != y));
            }
            (w, total)
        }
        _ => unreachable!(),
    }
}

fn step(mut z: Net, a: usize) -> Net {
    z[a / 2] += if a % 2 == 0 { 1 } else { -1 };
    z
}

fn legal(z: Net, a: usize) -> bool {
    z != step([0; 4], a) && z != step([0; 4], a ^ 1)
}

// Count actual ordered walks, with the mask used only on the first step.
fn walk(z: Net, k: usize, q: usize, mask: u16, visits: &mut Visits) {
    for a in 0..q {
        if mask & (1 << a) == 0 || !legal(z, a) {
            continue;
        }
        let v = step(z, a);
        if k % 2 == 0 {
            for x in 0..q {
                if v == step([0; 4], x) {
                    visits[k + 1][x] += 1;
                }
            }
        }
        if k + 1 < 5 {
            walk(v, k + 1, q, u16::MAX, visits);
        }
    }
}

fn check(b: usize) {
    let q = 2 * b;
    let mut states = BTreeSet::from([[0; 4]]);
    for k in 0..=4 {
        let mut next = BTreeSet::new();
        let (mut cases, mut totals, mut errors) = (0, 0, 0);
        let (mut off_axis, mut positive) = (0, 0);
        let mut points = [0; 6];
        for &z in &states {
            let mut allowed = 0u16;
            for a in 0..q {
                if legal(z, a) {
                    allowed |= 1 << a;
                    next.insert(step(z, a));
                }
            }
            let mut t = Vec::new();
            for (i, &v) in z.iter().enumerate() {
                for _ in 0..v.unsigned_abs() {
                    t.push(2 * i + usize::from(v < 0));
                }
            }
            for mask in 0..(1u16 << q) {
                if mask & !allowed != 0 {
                    continue;
                }
                cases += 1;
                let mut visits = [[0; 8]; 6];
                walk(z, k, q, mask, &mut visits);
                for j in [1, 3, 5] {
                    if j <= k {
                        continue;
                    }
                    let mut sum = 0;
                    for a in 0..q {
                        let (w, total) = weights(q as i64, k, &t, mask, j, a);
                        if a == 0 {
                            totals += 1;
                            errors += usize::from(total != visits[j].iter().sum::<i64>());
                        }
                        sum += w;
                        points[j] += 1;
                        errors += usize::from(w != visits[j][a]);
                        if z[a / 2] == 0 {
                            off_axis += 1;
                            positive += usize::from(visits[j][a] > 0);
                        }
                    }
                    assert_eq!(sum, visits[j].iter().sum::<i64>());
                }
            }
        }
        assert_eq!(errors, 0);
        println!(
            "{b},{k},{},{cases},{},{},{},{totals},{off_axis},{positive},{errors}",
            states.len(),
            points[1],
            points[3],
            points[5]
        );
        states = next;
    }
}

fn main() {
    println!("b,k,states,cases,w1_points,w3_points,w5_points,aggregate_checks,off_axis,positive_off_axis,mismatches");
    for b in 2..=4 {
        check(b);
    }
}
