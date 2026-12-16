// Fixed projective calculations on the small controls in PLAN.md.
// A form of degree d has d+1 slots, even when it vanishes at infinity.
// Coefficients go from Z^d through X^d.
type Poly = Vec<i64>;
type Matrix = Vec<Vec<Poly>>;

fn product(p: i64, a: &[i64], b: &[i64]) -> Poly {
    let mut z = vec![0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            z[i + j] += x * y;
        }
    }
    for a in &mut z {
        *a = a.rem_euclid(p)
    }
    z
}
fn add_multiple(p: i64, target: &mut [i64], c: i64, a: &[i64]) {
    assert_eq!(target.len(), a.len());
    for (z, x) in target.iter_mut().zip(a) {
        *z = (*z + c * x).rem_euclid(p)
    }
}
fn powers(p: i64, f: &[i64], d: usize) -> Vec<Poly> {
    let mut a = vec![vec![1]];
    for j in 1..=d {
        a.push(product(p, &a[j - 1], f));
    }
    a
}
// Coefficients of the quadratic in the previous abscissa. A=-3.
// Use a, minus the middle coefficient, c to form the symmetric resultant.
fn weights(p: i64, b: i64, t: i64, d: usize) -> Matrix {
    let a = vec![t * t, -2 * t, 1];
    let neg = vec![4 * b - 6 * t, 2 * (t * t - 3), 2 * t];
    let c = vec![9 - 4 * t * b, 6 * t - 4 * b, t * t];
    let ac = product(p, &a, &c);
    let mut s = vec![vec![2], neg.clone()];
    for j in 2..=d {
        let mut u = product(p, &neg, &s[j - 1]);
        add_multiple(p, &mut u, -1, &product(p, &ac, &s[j - 2]));
        s.push(u);
    }
    s[0] = vec![1]; // one diagonal term for i=j
    let ap = powers(p, &a, d);
    let cp = powers(p, &c, d);
    (0..=d)
        .map(|i| {
            (i..=d)
                .map(|j| product(p, &product(p, &ap[d - j], &cp[i]), &s[j - i]))
                .collect()
        })
        .collect()
}
fn extend(p: i64, f: &[i64], table: &Matrix) -> Poly {
    let mut next = vec![0; 2 * f.len() - 1];
    assert_eq!(f.len(), table.len());
    for (i, &x) in f.iter().enumerate() {
        for (v, &y) in table[i].iter().zip(&f[i..]) {
            add_multiple(p, &mut next, x * y, v);
        }
    }
    assert!(next.iter().any(|&v| v != 0));
    next
}
// Multiplicity of X-aZ by repeated exact division on a chart.
fn mult(p: i64, f: &[i64], a: i64) -> usize {
    let mut u = f.to_vec();
    let mut k = 0;
    while u.len() > 1 {
        let mut rem = u.pop().unwrap();
        for t in u.iter_mut().rev() {
            let r = (*t + a * rem) % p;
            *t = rem;
            rem = r;
        }
        if rem != 0 {
            break;
        }
        k += 1;
    }
    k
}
fn emit(
    p: i64,
    b: i64,
    xs: &[i64],
    prefix: &mut String,
    start: usize,
    m: usize,
    f: &[i64],
    q: &[Vec<Matrix>],
) {
    if prefix.len() == m {
        assert_eq!(f.len(), 1 + (1usize << (m - 1)));
        let inf = f.iter().rev().take_while(|&&v| v == 0).count();
        let mut total = inf;
        print!("{p},{b},{m},{prefix},{}", 2 * inf);
        for x in 0..p {
            let k = mult(p, f, x);
            print!(",{}", 2 * k);
            total += k;
        }
        assert!(total < f.len());
        println!();
        return;
    }
    for i in start..4 {
        let next = if f.is_empty() {
            vec![(p - xs[i]) % p, 1]
        } else {
            extend(p, f, &q[prefix.len() - 1][i])
        };
        prefix.push((b'0' + i as u8) as char);
        emit(p, b, xs, prefix, i, m, &next, q);
        prefix.pop();
    }
}
fn main() {
    // A deliberate even-order failure: over F7 both signs at 5 double to
    // the rational two-torsion point (0,0), but the input does not lift.
    let z = extend(7, &[2, 1], &weights(7, 0, 5, 1));
    assert_eq!(mult(7, &z, 0), 1);
    assert_eq!(z[2], 0);
    assert!((0..7).all(|v| v * v % 7 != 5));
    println!("p,b,m,tuple,infinity,by_x");
    for p in [11i64, 19] {
        for b in 1..p {
            if b == 2 || b == p - 2 {
                continue;
            }
            let mut xs = vec![];
            let mut others = vec![];
            for x in 0..p {
                let a = (x * x * x - 3 * x + b).rem_euclid(p);
                if a == 0 {
                    break;
                }
                if (1..p).any(|y| y * y % p == a) {
                    xs.push(x)
                } else {
                    others.push(x)
                }
            }
            if xs.len() + others.len() != p as usize || xs.len() < 2 || others.len() < 2 {
                continue;
            }
            xs.truncate(2);
            xs.extend_from_slice(&others[..2]);
            let q: Vec<Vec<_>> = (0..6)
                .map(|j| xs.iter().map(|&x| weights(p, b, x, 1 << j)).collect())
                .collect();
            for m in 1..=7 {
                emit(p, b, &xs, &mut String::new(), 0, m, &[], &q);
            }
        }
    }
}
