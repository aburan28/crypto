type Counts = [i64; 2];
fn digits(mut n: i64, q: i64) -> [i64; 3] {
    std::array::from_fn(|_| {
        let v = n % q;
        n /= q;
        v
    })
}
fn lines(q: i64) -> Vec<[i64; 3]> {
    (1..q.pow(3))
        .map(|n| digits(n, q))
        .filter(|x| x.iter().find(|&&a| a != 0) == Some(&1))
        .collect()
}
fn rank(mut rows: Vec<Vec<i64>>, q: i64) -> u32 {
    let mut r = 0;
    for j in 0..rows[0].len() {
        let Some(i) = (r..rows.len()).find(|&i| rows[i][j].rem_euclid(q) != 0) else {
            continue;
        };
        rows.swap(i, r);
        for i in r + 1..rows.len() {
            let x = rows[i][j];
            for a in j..rows[i].len() {
                rows[i][a] = (rows[r][j] * rows[i][a] - x * rows[r][a]).rem_euclid(q);
            }
        }
        r += 1;
    }
    r as u32
}
fn burnside(q: i64, s: i64, take_loop: bool) -> Counts {
    let mut c = [0; 2];
    let n = q.pow(if take_loop { 4 } else { 3 });
    for m in 0..n {
        let [x, y, z] = digits(m, q);
        let t = m / q.pow(3);
        let r = rank(vec![vec![x, z, t], vec![z, y, s * t], vec![t, s * t, 0]], q);
        let fixed = (q.pow(6 - r) - 1) / (q - 1);
        c[0] += fixed;
        c[1] += fixed * fixed;
    }
    c.map(|v| {
        assert_eq!(v % n, 0);
        v / n
    })
}
fn columns(q: i64, s: i64) -> Counts {
    let dirs = lines(q);
    let zero = dirs.len() as i64;
    let mut c = [zero, zero * zero];
    let image = |[a, b, h]: [i64; 3]| {
        vec![
            vec![a, 0, b, h],
            vec![0, b, a, s * h],
            vec![0, 0, 0, a + s * b],
        ]
    };
    let mut resonant = 0;
    for &f in &dirs {
        let map = image(f);
        let r = rank(map.clone(), q);
        if f[2] == 0 && (f[0] + s * f[1]).rem_euclid(q) == 0 {
            resonant += 1;
            assert_eq!(r, 2);
        }
        c[0] += q.pow(3 - r);
        c[1] += 2 * zero * q.pow(3 - r);
        for &g in &dirs {
            let mut joint = map.clone();
            joint.extend(image(g));
            c[1] += q.pow(6 - rank(joint, q));
        }
    }
    assert_eq!(resonant, 1);
    c
}
fn direct(s: i64) -> Counts {
    use std::collections::BTreeMap;
    let q = 3i64;
    let mut labels = vec![];
    for m in 1..q.pow(6) {
        let f = digits(m, q);
        let c = digits(m / q.pow(3), q);
        if f.iter().chain(&c).find(|&&x| x != 0) == Some(&1) {
            labels.push((c, f));
        }
    }
    let n = labels.len();
    let index: BTreeMap<_, _> = labels.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut gens = vec![];
    for k in 0..4 {
        let mut perm = vec![];
        for &(mut c, f) in &labels {
            let [a, b, h] = f;
            let d = [[a, 0, 0], [0, b, 0], [b, a, 0], [h, s * h, a + s * b]][k];
            for i in 0..3 {
                c[i] = (c[i] + d[i]).rem_euclid(q);
            }
            perm.push(index[&(c, f)]);
        }
        gens.push(perm);
    }
    [1, 2].map(|e| {
        let mut seen = vec![false; n.pow(e)];
        let mut orbits = 0;
        for start in 0..seen.len() {
            if seen[start] {
                continue;
            }
            orbits += 1;
            let mut todo = vec![start];
            seen[start] = true;
            while let Some(k) = todo.pop() {
                for g in &gens {
                    let h = g[k % n] + if e == 2 { n * g[k / n] } else { 0 };
                    if !seen[h] {
                        seen[h] = true;
                        todo.push(h);
                    }
                }
            }
        }
        orbits
    })
}
fn main() {
    for q in [3i64, 5, 7, 11, 13] {
        let c = columns(q, 1);
        for s in [-1, 1] {
            assert_eq!(c, columns(q, s));
            assert_eq!(c, burnside(q, s, true));
            if q == 3 {
                assert_eq!(c, direct(s));
            }
        }
        let raw = burnside(q, 1, false);
        assert!(raw[0] > c[0] && raw[1] > c[1] && raw[1] >= q.pow(7));
        println!("q={q} both signs orbits={c:?} omitted loop={raw:?}");
    }
}
