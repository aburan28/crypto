// Exact interpolation tests for fixed tiny cyclic examples.
// Adapted from #8382 (polynomial operations) and #8381 (Euclid).
type F = u64;
type V = Vec<F>;
const P: F = 1_000_003;
fn pow(mut a: F, mut e: usize) -> F {
    let mut x = 1;
    while e > 0 {
        if e & 1 != 0 {
            x = x * a % P;
        }
        a = a * a % P;
        e >>= 1;
    }
    x
}
fn inv(a: F) -> F {
    assert_ne!(a, 0);
    pow(a, P as usize - 2)
}
fn sub(a: F, b: F) -> F {
    (a + P - b) % P
}
fn val(v: &[F], t: F) -> F {
    v.iter().rev().fold(0, |x, a| (x * t + a) % P)
}
fn trim(a: &mut Vec<F>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}
fn div(mut a: Vec<F>, b: &[F]) -> (Vec<F>, Vec<F>) {
    let c = inv(*b.last().unwrap());
    let mut q = vec![0; a.len()];
    while a.len() >= b.len() {
        let i = a.len() - b.len();
        q[i] = a[i + b.len() - 1] * c % P;
        for j in 0..b.len() {
            a[i + j] = sub(a[i + j], q[i] * b[j] % P);
        }
        trim(&mut a);
    }
    trim(&mut q);
    (q, a)
}
fn strip(a: Vec<F>, b: Vec<F>) -> (Vec<F>, Vec<F>) {
    let (mut x, mut y) = (a.clone(), b.clone());
    while !y.is_empty() {
        let rem = div(x, &y).1;
        x = y;
        y = rem;
    }
    let c = inv(*x.last().unwrap());
    x.iter_mut().for_each(|z| *z = *z * c % P);
    let ((u, r), (v, s)) = (div(a, &x), div(b, &x));
    assert!(r.is_empty() && s.is_empty());
    (u, v)
}
fn add(mut a: V, b: &[F], c: F) -> V {
    a.resize(a.len().max(b.len()), 0);
    for (x, y) in a.iter_mut().zip(b) {
        *x = (*x + y * c) % P;
    }
    trim(&mut a);
    a
}
fn times(a: &[F], b: &[F]) -> V {
    let mut x = vec![0; a.len() + b.len()];
    for (i, y) in a.iter().enumerate() {
        for (j, z) in b.iter().enumerate() {
            x[i + j] = (x[i + j] + y * z) % P;
        }
    }
    trim(&mut x);
    x
}
fn fit(z: &[F], s: &[F], d: usize, m: usize) -> Option<V> {
    assert_eq!(s.len(), 2 * d - m + 1);
    assert_eq!(z.len(), s.len());
    assert_ne!(s[0], 0);
    assert_eq!(z[0], 0);
    let (mut a, mut b) = (vec![1], Vec::new());
    for (&x, &y) in z.iter().zip(s) {
        let c = sub(y, val(&b, x)) * inv(val(&a, x)) % P;
        b = add(b, &a, c);
        a = times(&a, &[sub(0, x), 1]);
    }
    let (mut u, mut v) = (vec![], vec![1]);
    while b.len() > d - m + 1 {
        let (q, r) = div(a, &b);
        let t = add(u, &times(&q, &v), P - 1);
        assert_eq!(t.len() + b.len(), z.len() + 2);
        (a, b) = (b, r);
        (u, v) = (v, t);
    }
    assert!(v.len() <= d + 1);
    if b.is_empty() {
        return None;
    }
    let (num, den) = strip(b, v);
    if den.len() < num.len() + m {
        return None;
    }
    for (&x, &y) in z.iter().zip(s) {
        let t = val(&den, x);
        if t == 0 || val(&num, x) != y * t % P {
            return None;
        }
    }
    Some(den)
}
fn samples(tags: &[F], n: usize) -> V {
    (0..P)
        .filter(|&z| tags.iter().all(|&x| x * z % P != 1))
        .take(n)
        .collect()
}
fn extract(mut den: V, tags: &[F]) -> Option<Vec<usize>> {
    let mut out = vec![];
    for (i, &x) in tags.iter().enumerate() {
        let t = inv(x);
        while val(&den, t) == 0 {
            let (q, r) = div(den, &[sub(0, t), 1]);
            assert!(r.is_empty());
            out.push(i);
            den = q;
        }
    }
    if den.len() == 1 {
        Some(out)
    } else {
        None
    }
}
// Force cancellation at the shared tag of two different shortest rows.
fn cancellation() {
    let labels = [1, 10, 100, 20, 90];
    let all: Vec<i64> = labels.iter().flat_map(|&x| [x, -x]).collect();
    let mut rows = vec![];
    for &a in &all {
        for &b in &all {
            for &c in &all {
                if (a + b + c - 111).rem_euclid(1009) == 0 {
                    rows.push([a, b, c]);
                }
            }
        }
    }
    assert_eq!(rows.len(), 12);
    assert!(!all.contains(&111));
    for tail in [inv(3), sub(0, 3 * inv(2) % P)] {
        let tags = [1, 2, 3, 4, tail];
        let z = samples(&tags, 10);
        let ys: V = z
            .iter()
            .map(|&x| {
                rows.iter()
                    .map(|v| {
                        v.iter().fold(1, |w, i| {
                            let j = labels.iter().position(|a| a == i).unwrap();
                            w * inv(sub(1, x * tags[j] % P)) % P
                        })
                    })
                    .sum::<F>()
                    % P
            })
            .collect();
        let base = if tail == inv(3) { 4 } else { 5 };
        for d in base..=6 {
            let n = 2 * d - 2;
            let den = fit(&z[..n], &ys[..n], d, 3).unwrap();
            assert_eq!(
                extract(den, &tags).unwrap(),
                (5 - base..5).collect::<Vec<_>>()
            );
        }
    }
}
