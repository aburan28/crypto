//! Standalone base-field check of the last reduction only. This executable
//! reads the printed witnesses and imports none of the generator code.
type Poly = Vec<i64>;
fn parse(line: &str, q: i64) -> Poly {
    let s = line.split_once('[').unwrap().1.split_once(']').unwrap().0;
    let p: Vec<i64> = s.split(", ").map(|x| x.parse().unwrap()).collect();
    assert!(p.iter().all(|&v| (0..q).contains(&v)));
    p
}
fn trim(mut a: Poly, q: i64) -> Poly {
    for c in &mut a {
        *c = c.rem_euclid(q)
    }
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}
fn mul(a: &[i64], b: &[i64], q: i64) -> Poly {
    let mut p = vec![0; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            p[i + j] += x * y
        }
    }
    trim(p, q)
}
fn sub(a: &[i64], b: &[i64], q: i64) -> Poly {
    let mut r = a.to_vec();
    r.resize(a.len().max(b.len()), 0);
    for (x, &y) in r.iter_mut().zip(b) {
        *x -= y
    }
    trim(r, q)
}
fn rem(a: &[i64], b: &[i64], q: i64) -> Poly {
    let inverse = (1..q).find(|x| *x * b.last().unwrap() % q == 1).unwrap();
    let mut r = trim(a.to_vec(), q);
    while r.len() >= b.len() {
        let k = r.len() - b.len();
        let m = r.last().unwrap() * inverse % q;
        for (i, c) in b.iter().enumerate() {
            r[i + k] = (r[i + k] - m * c).rem_euclid(q)
        }
        r.pop();
    }
    trim(r, q)
}
fn squarefree(a: &[i64], q: i64) -> bool {
    let mut x = a.to_vec();
    let mut y = trim(
        a.iter()
            .enumerate()
            .skip(1)
            .map(|(i, v)| i as i64 * v)
            .collect(),
        q,
    );
    while !y.is_empty() {
        let r = rem(&x, &y, q);
        x = y;
        y = r
    }
    x.len() == 1
}
fn verify(text: &str, q: i64) {
    let get = |key: &str| text.lines().find(|l| l.starts_with(key)).unwrap();
    assert!(get("q=").starts_with(&format!("q={q} ")));
    let pair = |key: &str| {
        let (left, right) = get(key).split_once("] ").unwrap();
        (parse(&format!("{left}]"), q), parse(right, q))
    };
    let r = parse(get("R="), q);
    let (d, u) = pair("trace positive ");
    let (e, v) = pair("compact A=");
    let (a, b) = pair("function ");
    assert_eq!((r.len(), d.len(), e.len()), (11, 17, 5));
    assert!(r[10] != 0 && d[16] == 1 && e[4] == 1 && a.len() <= 11 && b.len() <= 6);
    let support = mul(&d, &e, q);
    assert!(squarefree(&r, q) && squarefree(&support, q));
    for (x, y) in [(&d, &u), (&e, &v)] {
        assert!(rem(&sub(&mul(y, y, q), &r, q), x, q).is_empty());
    }
    let norm = sub(&mul(&a, &a, q), &mul(&r, &mul(&b, &b, q), q), q);
    assert_eq!(norm.len(), 21);
    assert_eq!(norm, mul(&[norm[20]], &support, q));
    assert!(rem(&sub(&a, &mul(&mul(&[-1], &b, q), &u, q), q), &d, q).is_empty());
    assert!(rem(&sub(&a, &mul(&b, &v, q), q), &e, q).is_empty());
    println!("F{q} reduction verified, norm scalar {}", norm[20]);
}
fn main() {
    verify(include_str!("witness-11.txt"), 11);
    verify(include_str!("witness-41.txt"), 41);
}
