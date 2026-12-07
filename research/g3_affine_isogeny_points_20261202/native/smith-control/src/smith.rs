//! Port of research/g3_affine_twist_20261121/smith.py (same control flow, same ordering of maps).
//! Scope: rationality check (maps_for_pairing) and Prop 4 fibre-norm symbols on toy split even
//! models. No isogeny is evaluated on points and no quartic model is built.

type Poly = Vec<i64>;

fn md(x: i64, p: i64) -> i64 {
    x.rem_euclid(p)
}
fn pw(mut b: i64, mut e: i64, p: i64) -> i64 {
    let mut r = 1i64;
    b = md(b, p);
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % p;
        }
        b = b * b % p;
        e >>= 1;
    }
    r
}
fn inv(a: i64, p: i64) -> i64 {
    pw(a, p - 2, p)
}

pub fn solve_kernel(rows: &[Vec<i64>], p: i64, ncols: usize) -> Vec<Vec<i64>> {
    let mut m: Vec<Vec<i64>> = rows.to_vec();
    let mut piv: Vec<usize> = Vec::new();
    let mut r = 0usize;
    for c in 0..ncols {
        let pr = (r..m.len()).find(|&i| md(m[i][c], p) != 0);
        let pr = match pr {
            Some(x) => x,
            None => continue,
        };
        m.swap(r, pr);
        let iv = inv(m[r][c], p);
        for x in m[r].iter_mut() {
            *x = md(*x * iv, p);
        }
        for i in 0..m.len() {
            if i != r && md(m[i][c], p) != 0 {
                let f = m[i][c];
                let row_r = m[r].clone();
                for (x, y) in m[i].iter_mut().zip(row_r.iter()) {
                    *x = md(*x - f * y, p);
                }
            }
        }
        piv.push(c);
        r += 1;
    }
    let mut basis = Vec::new();
    for fc in 0..ncols {
        if piv.contains(&fc) {
            continue;
        }
        let mut v = vec![0i64; ncols];
        v[fc] = 1;
        for (i, &pc) in piv.iter().enumerate() {
            v[pc] = md(-m[i][fc], p);
        }
        basis.push(v);
    }
    basis
}

pub fn polmul(a: &[i64], b: &[i64], p: i64) -> Poly {
    let mut r = vec![0i64; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            r[i + j] = md(r[i + j] + x * y, p);
        }
    }
    r
}

pub fn peval(a: &[i64], x: i64, p: i64) -> i64 {
    let mut v = 0i64;
    for c in a.iter().rev() {
        v = md(v * x + c, p);
    }
    v
}

pub fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

pub fn pgcd(a: &[i64], b: &[i64], p: i64) -> Poly {
    let mut a = trim(a.to_vec());
    let mut b = trim(b.to_vec());
    while !b.is_empty() {
        while a.len() >= b.len() {
            let f = a[a.len() - 1] * inv(b[b.len() - 1], p) % p;
            let sh = a.len() - b.len();
            let na: Poly = a
                .iter()
                .enumerate()
                .map(|(i, x)| md(x - f * if i >= sh { b[i - sh] } else { 0 }, p))
                .collect();
            a = trim(na);
            if a.is_empty() {
                break;
            }
        }
        std::mem::swap(&mut a, &mut b);
    }
    a
}

#[derive(Debug, PartialEq)]
pub enum Maps {
    /// kernel of dimension != 2 (python returns None) or all-zero quadratic (python "degenerate");
    /// both are recorded as "degenerate_system".
    Degenerate,
    List(Vec<(Poly, Poly)>),
}

pub fn maps_for_pairing(pairs: &[(i64, i64); 4], p: i64) -> Maps {
    let [(a1, b1), (a2, b2), (a3, b3), (a4, b4)] = *pairs;
    let nd = |x: i64| -> ([i64; 2], [i64; 2]) {
        let qn = md((x - a2) * (x - b2), p);
        let qd = md((x - a1) * (x - b1), p);
        ([qn * x % p, md(-qn, p)], [qd * x % p, md(-qd, p)])
    };
    let mut rows = Vec::new();
    for x in [a3, b3] {
        let (n, d) = nd(x);
        rows.push(vec![n[0], n[1], md(-d[0], p), md(-d[1], p)]);
    }
    let ker = solve_kernel(&rows, p, 4);
    if ker.len() != 2 {
        return Maps::Degenerate;
    }
    let (v1, v2) = (&ker[0], &ker[1]);
    let nd_at = |v: &[i64], x: i64| -> (i64, i64) {
        let (n, d) = nd(x);
        ((n[0] * v[0] + n[1] * v[1]) % p, (d[0] * v[2] + d[1] * v[3]) % p)
    };
    let q = |v: &[i64]| -> i64 {
        let (na, da) = nd_at(v, a4);
        let (nb, db) = nd_at(v, b4);
        md(na * db - nb * da, p)
    };
    let a = q(v1);
    let c = q(v2);
    let sum: Vec<i64> = v1.iter().zip(v2.iter()).map(|(x, y)| (x + y) % p).collect();
    let b = md(q(&sum) - a - c, p);
    let mut sols: Vec<(i64, i64)> = Vec::new();
    if a == 0 && b == 0 && c == 0 {
        return Maps::Degenerate;
    }
    if a == 0 {
        sols.push((1, 0));
        if b % p != 0 {
            sols.push((md(-c, p) * inv(b, p) % p, 1));
        }
    } else {
        let disc = md(b * b - 4 * a * c, p);
        if disc == 0 {
            sols.push((md(-b, p) * inv(2 * a, p) % p, 1));
        } else if pw(disc, (p - 1) / 2, p) == 1 {
            let r = (0..p).find(|x| x * x % p == disc).unwrap();
            for s in [r, md(-r, p)] {
                sols.push((md(-b + s, p) * inv(2 * a, p) % p, 1));
            }
        }
    }
    let mut out = Vec::new();
    for (l, m) in sols {
        let v: Vec<i64> = v1.iter().zip(v2.iter()).map(|(x, y)| md(l * x + m * y, p)).collect();
        let n = polmul(&polmul(&[md(-a2, p), 1], &[md(-b2, p), 1], p), &[md(-v[1], p), v[0]], p);
        let d = polmul(&polmul(&[md(-a1, p), 1], &[md(-b1, p), 1], p), &[md(-v[3], p), v[2]], p);
        let (n, d) = (trim(n), trim(d));
        if n.is_empty() || d.is_empty() || n.len().max(d.len()) != 4 {
            continue;
        }
        if pgcd(&n, &d, p).len() != 1 {
            continue;
        }
        let mut ok = true;
        for (a, b) in pairs.iter() {
            if md(peval(&n, *a, p) * peval(&d, *b, p) - peval(&n, *b, p) * peval(&d, *a, p), p) != 0 {
                ok = false;
            }
        }
        if ok {
            out.push((n, d));
        }
    }
    Maps::List(out)
}

pub fn norm_mod(g: &[i64], f: &[i64], p: i64) -> i64 {
    let d = g.len() - 1;
    let red = |a: &[i64]| -> Poly {
        let mut a = a.to_vec();
        let mut k = a.len();
        while k > d {
            k -= 1;
            let t = a[k];
            if t != 0 {
                for j in 0..=d {
                    a[k - d + j] = md(a[k - d + j] - t * g[j], p);
                }
            }
        }
        a.extend(std::iter::repeat(0).take(d));
        a.truncate(d);
        a
    };
    let fr = red(f);
    let mut cols: Vec<Poly> = Vec::new();
    let mut xk: Poly = vec![0; d];
    xk[0] = 1;
    for _ in 0..d {
        cols.push(red(&polmul(&fr, &xk, p)));
        xk = red(&polmul(&xk, &[0, 1], p));
    }
    let mut mm: Vec<Vec<i64>> = (0..d).map(|i| (0..d).map(|j| cols[j][i]).collect()).collect();
    let mut det = 1i64;
    for c in 0..d {
        let pr = match (c..d).find(|&i| mm[i][c] % p != 0) {
            Some(x) => x,
            None => return 0,
        };
        if pr != c {
            mm.swap(c, pr);
            det = -det;
        }
        det = md(det * mm[c][c], p);
        let iv = inv(mm[c][c], p);
        for i in c + 1..d {
            let f = mm[i][c] * iv % p;
            let rc = mm[c].clone();
            for (x, y) in mm[i].iter_mut().zip(rc.iter()) {
                *x = md(*x - f * y, p);
            }
        }
    }
    md(det, p)
}

pub fn prop4_symbols(n: &[i64], d: &[i64], f: &[i64], p: i64) -> Vec<i64> {
    let mut syms = Vec::new();
    let len = n.len().min(d.len()) + 4; // python zip(N+[0]*4, D+[0]*4)
    for t0 in 0..p {
        let g: Poly = (0..len)
            .map(|i| md(n.get(i).copied().unwrap_or(0) - t0 * d.get(i).copied().unwrap_or(0), p))
            .collect();
        let mut g = trim(g);
        if g.len() != 4 {
            continue;
        }
        let iv = inv(g[3], p);
        for x in g.iter_mut() {
            *x = *x * iv % p;
        }
        let dg: Vec<i64> = (1..4).map(|i| (i as i64 * g[i]) % p).collect();
        if pgcd(&g, &dg, p).len() != 1 {
            continue;
        }
        let v = norm_mod(&g, f, p);
        if v == 0 {
            continue;
        }
        syms.push(if pw(v, (p - 1) / 2, p) == 1 { 1 } else { -1 });
    }
    syms
}

/// Row result: None = degenerate_system; Some(list of per-map sorted-unique symbol sets).
pub fn smith_row(u: &[i64], c: i64, pairs: &[(usize, usize); 4], p: i64) -> Option<Vec<Vec<i64>>> {
    let mut f: Poly = vec![c];
    for &x in u {
        f = polmul(&f, &[md(-x, p), 1], p);
    }
    let pp: [(i64, i64); 4] = [
        (u[pairs[0].0], u[pairs[0].1]),
        (u[pairs[1].0], u[pairs[1].1]),
        (u[pairs[2].0], u[pairs[2].1]),
        (u[pairs[3].0], u[pairs[3].1]),
    ];
    match maps_for_pairing(&pp, p) {
        Maps::Degenerate => None,
        Maps::List(maps) => Some(
            maps.iter()
                .map(|(n, d)| {
                    let mut s = prop4_symbols(n, d, &f, p);
                    s.sort();
                    s.dedup();
                    s
                })
                .collect(),
        ),
    }
}
