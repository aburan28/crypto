//! Exhaustive controls on three axes. Each signed vector is listed just once.
type V = [i32; 3];

fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
fn norm(a: V) -> i32 {
    a.into_iter().map(i32::abs).sum()
}
fn residue(a: V, p: i32) -> V {
    a.map(|x| x.rem_euclid(p))
}

fn ball(n: i32) -> Vec<V> {
    let mut out = Vec::new();
    for i in -n..=n {
        for j in -n..=n {
            for k in -n..=n {
                let v = [i, j, k];
                if norm(v) <= n && norm(v) % 2 == n % 2 {
                    out.push(v);
                }
            }
        }
    }
    out
}

// Canonical quotient representatives modulo the short kernel.
fn reduce(a: V, basis: &[V; 3], p: i32) -> V {
    let mut r = residue(a, p);
    for (i, row) in basis.iter().enumerate() {
        r = residue(sub(r, row.map(|x| x * r[i])), p);
    }
    r
}

fn check(p: i32, w: V, expected_rank: usize) {
    assert!(p > 14 && (2..p).all(|i| p % i != 0));
    let value = |a: V| (a[0] * w[0] + a[1] * w[1] + a[2] * w[2]).rem_euclid(p) as usize;
    let mut basis = [[0; 3]; 3];
    let short: Vec<_> = ball(8).into_iter().filter(|&a| value(a) == 0).collect();
    for &a in &short {
        let r = reduce(a, &basis, p);
        if let Some(i) = r.iter().position(|&x| x != 0) {
            let inv = (1..p).find(|y| r[i] * y % p == 1).unwrap();
            basis[i] = residue(r.map(|x| x * inv), p);
        }
    }
    let rank = basis.iter().filter(|&&r| r != [0; 3]).count();
    assert_eq!(rank, expected_rank);
    assert!(short.iter().all(|&a| reduce(a, &basis, p) == [0; 3]));
    assert!(basis.iter().all(|&a| value(a) == 0));

    let triples = ball(3);
    let offsets = ball(4);
    assert_eq!((triples.len(), offsets.len()), (44, 85));
    let mut fibers = vec![Vec::new(); p as usize];
    for (j, &u) in offsets.iter().enumerate() {
        fibers[value(u)].push(j);
    }
    let mut rows = Vec::new();
    let mut menus = vec![Vec::new(); p as usize];
    for &x in &triples {
        for &v in &offsets {
            let row = add(v, x);
            menus[value(row)].push(rows.len());
            rows.push((x, v, reduce(row, &basis, p)));
        }
    }
    let mut counts = [0usize; 5]; // same, distinct short, long at min 6/8/10
    let mut collapsed = 0;
    let mut survives = 0;
    let mut raw = vec![false; rows.len()];
    let mut long = raw.clone();
    let mut live = raw.clone();
    for (e, menu) in menus.iter().enumerate().skip(1) {
        for (pos, &i) in menu.iter().enumerate() {
            let (x, v, q) = rows[i];
            // Independently recover *each* partner from the offset fiber
            // at v + (x-y), with the same ordering as the endpoint scan.
            let mut inverse = Vec::new();
            for (t, &y) in triples.iter().enumerate() {
                for &j in &fibers[value(add(v, sub(x, y)))] {
                    inverse.push(t * offsets.len() + j);
                }
            }
            assert_eq!(&inverse, menu);
            for &j in &menu[pos + 1..] {
                let (y, u, r) = rows[j];
                let z = sub(x, y);
                let delta = add(sub(v, u), z);
                assert_eq!(delta, sub(add(x, v), add(y, u)));
                assert_eq!(value(delta), 0);
                assert_eq!(value(add(y, u)), e);
                let n = norm(delta);
                assert!(n <= 14 && n % 2 == 0);
                assert_eq!(q == r, reduce(delta, &basis, p) == [0; 3]);
                if n == 0 {
                    counts[0] += 1;
                    continue;
                }
                raw[i] = true;
                raw[j] = true;
                if n <= 8 {
                    counts[1] += 1;
                    assert_eq!(q, r);
                    continue;
                }
                let m = norm(sub(u, z)).min(norm(add(v, z)));
                assert_eq!(m, norm(sub(v, delta)).min(norm(add(u, delta))));
                assert!(matches!(m, 6 | 8 | 10));
                counts[(m / 2 - 1) as usize] += 1;
                long[i] = true;
                long[j] = true;
                if q == r {
                    collapsed += 1;
                } else {
                    survives += 1;
                    live[i] = true;
                    live[j] = true;
                }
            }
        }
    }
    assert_eq!(counts[2..].iter().sum::<usize>(), collapsed + survives);
    let pairs: usize = menus[1..]
        .iter()
        .map(|m| m.len() * m.len().saturating_sub(1) / 2)
        .sum();
    assert_eq!(counts.iter().sum::<usize>(), pairs);
    let total = |a: Vec<bool>| a.into_iter().filter(|&v| v).count();
    let [same, small, six, eight, ten] = counts;
    let [a, b, c] = w;
    println!("{p},{a},{b},{c},{rank},{},{same},{small},{six},{eight},{ten},{collapsed},{survives},{},{},{}",
             menus[0].len(),total(raw),total(long),total(live));
}

fn main() {
    println!("p,w1,w2,w3,rank,zero_labels,same_pairs,short_pairs,min6_pairs,min8_pairs,min10_pairs,long_collapsed,long_survive,raw_labels,long_labels,live_labels");
    check(17, [1, 1, 3], 2);
    check(127, [1, 5, 41], 1);
    check(1009, [1, 7, 49], 2);
    check(1009, [1, 5, 61], 1);
    check(1009, [1, 9, 81], 0);
}
