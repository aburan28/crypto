// Necessary equations for polynomial permutations of two fixed public sets.
// All arithmetic is in F_p. A monomial is five exponents in five-bit fields.
use std::collections::{BTreeMap, HashMap};
type F = u64;
const P: F = (1 << 61) - 1;
const D: usize = 18;
type Poly = BTreeMap<u32, F>;
fn add(x: F, y: F) -> F {
    let a = x + y;
    if a >= P {
        a - P
    } else {
        a
    }
}
fn sub(x: F, y: F) -> F {
    if x >= y {
        x - y
    } else {
        x + P - y
    }
}
fn mul(x: F, y: F) -> F {
    let a = x as u128 * y as u128;
    add((a as F) & P, (a >> 61) as F)
}
fn power(mut x: F, mut n: F) -> F {
    let mut r = 1;
    while n != 0 {
        if n & 1 != 0 {
            r = mul(r, x);
        }
        n >>= 1;
        x = mul(x, x);
    }
    r
}
fn inv(x: F) -> F {
    assert_ne!(x, 0);
    power(x, P - 2)
}
fn recenter(t: &mut [F]) {
    let m = mul(t.iter().copied().fold(0, add), inv(t.len() as F));
    for x in t {
        *x = sub(*x, m);
    }
}
fn moments(t: &[F]) -> Vec<F> {
    let z = inv(t.len() as F);
    let mut s = vec![0; D + 1];
    for &x in t {
        let mut u = z;
        for j in &mut s {
            *j = add(*j, u);
            u = mul(u, x);
        }
    }
    assert_eq!(s[1], 0);
    assert_ne!(s[2], 0);
    s
}
fn targets() -> (Vec<F>, Vec<F>) {
    let mut a = vec![0];
    for _ in 0..10 {
        let mut b = vec![];
        for x in a {
            let u = power(add(x, 2), 1 << 59);
            assert_eq!(mul(u, u), add(x, 2));
            b.extend([u, P - u]);
        }
        a = b;
    }
    a.sort_unstable();
    a.dedup();
    assert_eq!(a.len(), 1024);
    let b: Vec<_> = a
        .iter()
        .copied()
        .filter(|&x| {
            let f = add(mul(sub(mul(x, x), 3), x), 0x54aa66b458b77ec);
            power(f, (P - 1) / 2) == 1
        })
        .collect();
    assert_eq!(b.len(), 486);
    (a, b)
}
fn unit(i: usize) -> u32 {
    1 << (5 * i)
}
fn product(a: &Poly, b: &Poly) -> Poly {
    let mut c = Poly::new();
    for (&i, &x) in a {
        for (&j, &y) in b {
            let z = c.entry(i + j).or_default();
            *z = add(*z, mul(x, y));
        }
    }
    c.retain(|_, x| *x != 0);
    c
}
fn combine(a: &Poly, x: F, b: &Poly, y: F) -> Poly {
    let mut c = Poly::new();
    for (&i, &u) in a {
        c.insert(i, mul(u, x));
    }
    for (&i, &v) in b {
        let z = c.entry(i).or_default();
        *z = sub(*z, mul(v, y));
    }
    c.retain(|_, z| *z != 0);
    c
}
fn compositions(k: usize, d: usize) -> Vec<u32> {
    fn visit(k: usize, d: usize, m: u32, b: &mut Vec<u32>) {
        if d == 1 {
            b.push(m + k as u32);
            return;
        }
        for j in 0..=k {
            visit(k - j, d - 1, m + unit(d - 1) * j as u32, b);
        }
    }
    let mut b = vec![];
    visit(k, d, 0, &mut b);
    b
}
fn forms(y: &[F], d: usize, top: usize) -> Vec<Vec<Poly>> {
    let n = y.len();
    let mut x: Vec<F> = (0..n as F).collect();
    recenter(&mut x);
    let yk = moments(y);
    let cols: Vec<_> = (1..=d)
        .map(|i| {
            let mut f: Vec<_> = x.iter().map(|&v| power(v, i as F)).collect();
            recenter(&mut f);
            f
        })
        .collect();
    // The coefficient of c^e is its multinomial times the mean product.
    let mut fact = vec![1; D + 1];
    for i in 1..=D {
        fact[i] = mul(fact[i - 1], i as F);
    }
    let mut m = vec![Poly::new(); top + 1];
    let mut eval = HashMap::new();
    eval.insert(0u32, vec![inv(n as F); n]);
    for (k, form) in m.iter_mut().enumerate().skip(1) {
        let mut next = HashMap::new();
        for key in compositions(k, d) {
            let col = key.trailing_zeros() as usize / 5;
            let a = &eval[&(key - unit(col))];
            let mut value = Vec::with_capacity(n);
            let mut total = 0;
            for (&prev, &f) in a.iter().zip(&cols[col]) {
                let z = mul(prev, f);
                total = add(total, z);
                value.push(z);
            }
            next.insert(key, value);
            let denom = (0..d).fold(1, |c, i| mul(c, fact[((key >> (5 * i)) & 31) as usize]));
            let z = mul(total, mul(fact[k], inv(denom)));
            if z != 0 {
                form.insert(key, z);
            }
        }
        eval = next;
    }
    assert!(m[1].is_empty());
    let mut g = vec![vec![]; top + 1];
    let mut a = Poly::from([(0, 1)]);
    for k in 2..=top {
        if k % 2 == 0 {
            a = product(&a, &m[2]);
            if k > 2 {
                g[k].push(combine(&m[k], power(yk[2], (k / 2) as F), &a, yk[k]));
            }
        } else if yk[3] == 0 {
            assert_eq!(yk[k], 0);
            g[k].push(m[k].clone());
        } else if k >= 5 {
            let b = product(&m[3], &pow_form(&m[2], (k - 3) / 2));
            g[k].push(combine(
                &m[k],
                mul(yk[3], power(yk[2], ((k - 3) / 2) as F)),
                &b,
                yk[k],
            ));
        }
    }
    if yk[3] != 0 && top >= 6 {
        g[6].push(combine(
            &product(&m[3], &m[3]),
            power(yk[2], 3),
            &pow_form(&m[2], 3),
            mul(yk[3], yk[3]),
        ));
    }
    g
}
fn pow_form(a: &Poly, n: usize) -> Poly {
    (0..n).fold(Poly::from([(0, 1)]), |b, _| product(&b, a))
}

// Form a basis of the new degree from all variables times the last
// basis, followed by the fresh constraints. Every pivot is normalized.
type Row = Vec<(usize, F)>;
fn insert(mut w: Vec<F>, rows: &mut [Row]) {
    for i in 0..w.len() {
        let z = w[i];
        if z == 0 {
            continue;
        }
        if rows[i].is_empty() {
            let a = inv(z);
            rows[i] = w
                .iter()
                .copied()
                .enumerate()
                .skip(i)
                .filter(|&(_, t)| t != 0)
                .map(|(j, t)| (j, mul(a, t)))
                .collect();
            assert_eq!(rows[i][0], (i, 1));
            return;
        }
        for &(j, t) in &rows[i] {
            w[j] = sub(w[j], mul(z, t));
        }
        assert_eq!(w[i], 0);
    }
}
fn span(name: &str, mut y: Vec<F>, d: usize, top: usize, exclude: bool) {
    recenter(&mut y);
    let g = forms(&y, d, top);
    let mut old: Vec<Row> = vec![];
    let mut keys = vec![0];
    let mut complete = false;
    for (k, fresh) in g.iter().enumerate().skip(1) {
        let space = compositions(k, d);
        let n = space.len();
        let index: HashMap<_, _> = space.iter().enumerate().map(|(i, &x)| (x, i)).collect();
        assert_eq!(index.len(), n);
        let mut rows = vec![vec![]; n];
        let mut extra = Vec::new();
        for i in 0..d {
            let map: Vec<_> = keys.iter().map(|&x| index[&(x + unit(i))]).collect();
            for r in old.iter().filter(|v| !v.is_empty()) {
                let pivot = map[r[0].0];
                let moved: Row = r.iter().map(|&(j, t)| (map[j], t)).collect();
                if rows[pivot].is_empty() {
                    rows[pivot] = moved;
                } else {
                    extra.push(moved);
                }
            }
        }
        for r in extra {
            let mut w = vec![0; n];
            for (j, t) in r {
                w[j] = t;
            }
            insert(w, &mut rows);
        }
        for r in fresh {
            let mut w = vec![0; n];
            for (&x, &t) in r {
                w[index[&x]] = t;
            }
            insert(w, &mut rows);
        }
        let rank = rows.iter().filter(|r| !r.is_empty()).count();
        println!(
            "{name},{},{d},{k},{},{n},{rank},{}",
            y.len(),
            fresh.len(),
            n - rank
        );
        if rank == n {
            complete = true;
            break;
        }
        old = rows;
        keys = space;
    }
    assert_eq!(complete, exclude);
}
fn main() {
    println!("set,n,variables,degree,new_forms,columns,rank,corank");
    // Actual images and a permutation of a symmetric interval must survive.
    span(
        "cubic",
        (0u64..19).map(|t| t * t * t + 5 * t + 1).collect(),
        3,
        12,
        false,
    );
    span("reverse", (0u64..21).rev().collect(), 3, 12, false);
    let (all, lifting) = targets();
    span("all", all, 5, D, true);
    span("lifting", lifting, 5, D, true);
}
