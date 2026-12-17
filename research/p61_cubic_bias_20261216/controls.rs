// rustc --edition=2021 -D warnings -C overflow-checks=yes -O controls.rs -o /tmp/cubic-controls
// /tmp/cubic-controls | cmp - controls.csv
// Ascending coefficients. A matrix row indexes a jet order and a power of X.
const A: usize = 27;
const B: usize = 2;
const T: usize = 3;
const W: usize = A + B + 2 * T;
const N: usize = 2 * A * B;
type Cubic = [i32; 4];
type Row = [i32; N];

fn pow(p: i32, mut v: i32, mut e: i32) -> i32 {
    let mut r = 1;
    while e > 0 {
        if e % 2 == 1 {
            r = r * v % p;
        }
        v = v * v % p;
        e /= 2;
    }
    r
}

fn eval(p: i32, f: &Cubic, x: i32) -> i32 {
    f.iter().rev().fold(0, |s, c| (s * x + c) % p)
}

fn half_power(p: i32, f: &Cubic) -> Vec<i32> {
    let mut q = vec![1];
    for _ in 0..(p - 1) / 2 {
        let mut next = vec![0; q.len() + 3];
        for (i, &c) in q.iter().enumerate() {
            for (j, &v) in f.iter().enumerate() {
                next[i + j] = (next[i + j] + c * v) % p;
            }
        }
        q = next;
    }
    q
}

// At A'=(p-1)/2, B=2 the last first-block i and j=1 collide with
// the first power-block column. This tests independence only.
fn boundary(p: i32) {
    let mut q = half_power(p, &[0, 0, 0, 1]);
    let i = (p as usize - 3) / 2;
    q[p as usize + i] -= 1;
    assert!(q.iter().all(|&v| v == 0));
}

fn kernel(p: i32, rows: &[Row]) -> (Row, usize) {
    let mut m = rows.to_vec();
    let mut pivot = Vec::new();
    for j in 0..N {
        let r = pivot.len();
        let Some(k) = (r..m.len()).find(|&k| m[k][j] != 0) else {
            continue;
        };
        m.swap(r, k);
        let inv = pow(p, m[r][j], p - 2);
        for v in &mut m[r] {
            *v = *v * inv % p;
        }
        let top = m[r];
        for row in &mut m[r + 1..] {
            let c = row[j];
            if c != 0 {
                for l in j..N {
                    row[l] = (row[l] - c * top[l]).rem_euclid(p);
                }
            }
        }
        pivot.push(j);
    }
    let dot = |row: &Row, v: &Row| row.iter().zip(v).map(|(x, y)| x * y).sum::<i32>() % p;
    let mut v = [0; N];
    v[(0..N).find(|j| !pivot.contains(j)).unwrap()] = 1;
    for (r, &j) in pivot.iter().enumerate().rev() {
        v[j] = (-dot(&m[r], &v)).rem_euclid(p);
    }
    assert!(v.contains(&1) && rows.iter().all(|row| dot(row, &v) == 0));
    (v, pivot.len())
}

// Repeated division by X-x checks the expanded polynomial without the jets.
fn divisible(p: i32, f: &[i32], x: i32) -> bool {
    let mut q = f.to_vec();
    for _ in 0..T {
        let mut carry = q.pop().unwrap();
        for c in q.iter_mut().rev() {
            let old = *c;
            *c = carry;
            carry = (old + carry * x) % p;
        }
        if carry != 0 {
            return false;
        }
    }
    true
}

fn auxiliary(p: i32, f: &Cubic, s: i32, signs: &[i32]) -> usize {
    let h = (p as usize - 1) / 2;
    let cap = A - 1 + p as usize * (B - 1) + 3 * h;
    assert!(2 * A + 3 <= p as usize && T * W < N && cap < T * p as usize);
    let power = half_power(p, f);
    let mut m = vec![[0; N]; T * W];
    let mut seen = vec![false; cap + 1];
    for col in 0..N {
        let (e, i, j) = (col / (A * B), col / B % A, col % B);
        let lead = i + j * p as usize + 3 * h * e;
        assert!(!seen[lead]);
        seen[lead] = true;
        let mut jet = vec![0; i + 1];
        jet[i] = 1;
        for k in 0..T {
            assert!(jet.len() <= i + 2 * k + 1 && jet.len() + j <= W);
            let mut next = vec![0; jet.len() + 2];
            for (d, &c) in jet.iter().enumerate() {
                m[W * k + d + j][col] = if e == 0 { c } else { (s * c).rem_euclid(p) };
                // f J' + (eh-k) f' J, using monomials of J and f.
                for (l, &b) in f.iter().enumerate() {
                    if d + l > 0 {
                        let w = d as i32 + ((e * h) as i32 - k as i32) * l as i32;
                        let r = &mut next[d + l - 1];
                        *r = (*r + w * c * b).rem_euclid(p);
                    }
                }
            }
            jet = next;
        }
    }
    let (v, rank) = kernel(p, &m);
    let mut poly = vec![0; cap + 1];
    for (col, &c) in v.iter().enumerate() {
        let (e, i, j) = (col / (A * B), col / B % A, col % B);
        let g: &[i32] = if e == 0 { &[1] } else { &power };
        for (a, &b) in g.iter().enumerate() {
            let v = &mut poly[a + i + j * p as usize];
            *v = (*v + c * b) % p;
        }
    }
    let degree = poly.iter().rposition(|&v| v != 0).unwrap();
    let mut n = 0;
    for (x, &sign) in signs.iter().enumerate() {
        if sign == s {
            assert!(divisible(p, &poly, x as i32));
            n += 1;
        }
    }
    assert!(n * T <= degree && degree <= cap);
    rank
}

fn run(p: i32, all: bool) {
    boundary(p);
    let mut roots = vec![0_i32; p as usize];
    for y in 0..p {
        roots[(y * y % p) as usize] += 1;
    }
    let cubics: Vec<Cubic> = if all {
        (0..p.pow(3))
            .map(|i| [i % p, i / p % p, i / (p * p), 1])
            .collect()
    } else {
        // Triple root, double root, three distinct roots, one root, no roots.
        let a = (1..p).find(|&a| roots[a as usize] == 0).unwrap();
        let b = (1..p)
            .find(|&b| (0..p).all(|x| eval(p, &[b, 1, 0, 1], x) != 0))
            .unwrap();
        vec![
            [0, 0, 0, 1],
            [0, 0, p - 1, 1],
            [0, p - 1, 0, 1],
            [0, p - a, 0, 1],
            [b, 1, 0, 1],
        ]
    };
    let (mut repeated, mut irreducible, mut pos, mut neg, mut zeros, mut max_bias) =
        (0, 0, 0, 0, 0, 0);
    let mut ranks = Vec::new();
    for f in &cubics {
        let mut signs = Vec::new();
        let mut bias = 0;
        let mut repeat = false;
        for x in 0..p {
            let y = eval(p, f, x);
            let s = roots[y as usize] - 1;
            assert_eq!(pow(p, y, (p - 1) / 2), s.rem_euclid(p));
            repeat |= y == 0 && (3 * x * x + 2 * f[2] * x + f[1]) % p == 0;
            bias += s;
            signs.push(s);
        }
        let n = signs.iter().filter(|&&s| s == 1).count() as i32;
        let m = signs.iter().filter(|&&s| s == -1).count() as i32;
        let z = p - n - m;
        assert!(z <= 3 && n - m == bias && 2 * n == p - z + bias && 2 * m == p - z - bias);
        max_bias = max_bias.max(bias.abs());
        pos += n;
        neg += m;
        zeros += z;
        repeated += i32::from(repeat);
        irreducible += i32::from(z == 0);
        if !all {
            for s in [1, -1] {
                ranks.push(auxiliary(p, f, s, &signs));
            }
        }
    }
    if all {
        assert_eq!(
            (pos, neg, zeros),
            (p.pow(3) * (p - 1) / 2, p.pow(3) * (p - 1) / 2, p.pow(3))
        );
        assert_eq!((repeated, irreducible), (p * p, (p.pow(3) - p) / 3));
    } else {
        assert_eq!((repeated, irreducible), (2, 1));
        ranks.sort_unstable();
        assert_eq!(ranks, [82, 82, 84, 84, 86, 86, 86, 86, 86, 86]);
    }
    let mode = if all { "all" } else { "sample" };
    let lo = ranks.iter().min().unwrap_or(&0);
    let hi = ranks.iter().max().unwrap_or(&0);
    println!(
        "{p},{mode},{},{repeated},{irreducible},{pos},{neg},{zeros},{max_bias},{},{lo},{hi}",
        cubics.len(),
        ranks.len()
    );
}

fn main() {
    println!(
        "p,mode,cubics,repeated,irreducible,plus,minus,zeros,max_abs_sum,systems,min_rank,max_rank"
    );
    for p in [7, 11, 13, 17, 19, 23, 29] {
        run(p, true);
    }
    for p in [59, 61, 101, 127, 257] {
        run(p, false);
    }
}
