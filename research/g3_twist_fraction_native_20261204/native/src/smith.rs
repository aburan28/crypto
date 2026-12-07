//! Smith 2009 Prop. 4 ground truth for pair-type kernels on split even models
//! (`research/g3_affine_twist_20261121/smith.py`, ported). Rational trigonal maps
//! g = N/D with g(a_k) = g(b_k) for the four pairs; the kernel passes iff
//! prod_{g(x) = t0} F(x) is a square in F_p (constant in t0).

use crate::census::{pgcd, pmul, trim};
use crate::ff::{legendre, modpow};

fn inv(a: u64, p: u64) -> u64 {
    modpow(a % p, p - 2, p)
}

fn solve_kernel(rows: &[Vec<u64>], p: u64, ncols: usize) -> Vec<Vec<u64>> {
    let mut m: Vec<Vec<u64>> = rows.to_vec();
    let mut piv: Vec<usize> = Vec::new();
    let mut r = 0usize;
    for c in 0..ncols {
        let pr = (r..m.len()).find(|&i| m[i][c] % p != 0);
        let Some(pr) = pr else { continue };
        m.swap(r, pr);
        let iv = inv(m[r][c], p);
        m[r] = m[r].iter().map(|&x| x * iv % p).collect();
        for i in 0..m.len() {
            if i != r && m[i][c] % p != 0 {
                let f = m[i][c];
                let mr = m[r].clone();
                m[i] = m[i].iter().zip(mr.iter()).map(|(&x, &y)| (x + p - f * y % p) % p).collect();
            }
        }
        piv.push(c);
        r += 1;
    }
    let free: Vec<usize> = (0..ncols).filter(|c| !piv.contains(c)).collect();
    free.iter()
        .map(|&fc| {
            let mut v = vec![0u64; ncols];
            v[fc] = 1;
            for (i, &pc) in piv.iter().enumerate() {
                v[pc] = (p - m[i][fc] % p) % p;
            }
            v
        })
        .collect()
}

fn peval(a: &[u64], x: u64, p: u64) -> u64 {
    a.iter().rev().fold(0u64, |v, &c| (v * x + c) % p)
}

pub enum Maps {
    Degenerate,
    NoSystem,
    List(Vec<(Vec<u64>, Vec<u64>)>),
}

pub fn maps_for_pairing(pairs: &[(u64, u64); 4], p: u64) -> Maps {
    let [(a1, b1), (a2, b2), (a3, b3), (a4, b4)] = *pairs;
    let nd = |x: u64| -> ([u64; 2], [u64; 2]) {
        let qn = (x + p - a2) % p * ((x + p - b2) % p) % p;
        let qd = (x + p - a1) % p * ((x + p - b1) % p) % p;
        ([qn * x % p, (p - qn) % p], [qd * x % p, (p - qd) % p])
    };
    let mut rows = Vec::new();
    for x in [a3, b3] {
        let (n, d) = nd(x);
        rows.push(vec![n[0], n[1], (p - d[0]) % p, (p - d[1]) % p]);
    }
    let ker = solve_kernel(&rows, p, 4);
    if ker.len() != 2 {
        return Maps::NoSystem;
    }
    let (v1, v2) = (&ker[0], &ker[1]);
    let nd_at = |v: &[u64], x: u64| -> (u64, u64) {
        let (n, d) = nd(x);
        ((n[0] * v[0] + n[1] * v[1]) % p, (d[0] * v[2] + d[1] * v[3]) % p)
    };
    let q = |v: &[u64]| -> u64 {
        let (na, da) = nd_at(v, a4);
        let (nb, db) = nd_at(v, b4);
        (na * db % p + p - nb * da % p) % p
    };
    let a = q(v1);
    let c = q(v2);
    let s: Vec<u64> = v1.iter().zip(v2.iter()).map(|(&x, &y)| (x + y) % p).collect();
    let b = ((q(&s) + 2 * p) - a - c) % p;
    if a == 0 && b == 0 && c == 0 {
        return Maps::Degenerate;
    }
    let mut sols: Vec<(u64, u64)> = Vec::new();
    if a == 0 {
        sols.push((1, 0));
        if b % p != 0 {
            sols.push(((p - c) % p * inv(b, p) % p, 1));
        }
    } else {
        let disc = (b * b % p + p * 4 - 4 * a % p * c % p) % p;
        if disc == 0 {
            sols.push(((p - b) % p * inv(2 * a, p) % p, 1));
        } else if modpow(disc, (p - 1) / 2, p) == 1 {
            let r = (0..p).find(|&x| x * x % p == disc).unwrap();
            for sr in [r, (p - r) % p] {
                sols.push(((p - b + sr) % p * inv(2 * a, p) % p, 1));
            }
        }
    }
    let mut out = Vec::new();
    for (l, m) in sols {
        let v: Vec<u64> = v1.iter().zip(v2.iter()).map(|(&x, &y)| (l * x + m * y) % p).collect();
        let n = trim(pmul(&pmul(&[(p - a2) % p, 1], &[(p - b2) % p, 1], p), &[(p - v[1]) % p, v[0]], p));
        let d = trim(pmul(&pmul(&[(p - a1) % p, 1], &[(p - b1) % p, 1], p), &[(p - v[3]) % p, v[2]], p));
        if n.is_empty() || d.is_empty() || n.len().max(d.len()) != 4 {
            continue;
        }
        if pgcd(&n, &d, p).len() != 1 {
            continue;
        }
        let ok = pairs.iter().all(|&(x, y)| (peval(&n, x, p) * peval(&d, y, p) % p + p - peval(&n, y, p) * peval(&d, x, p) % p) % p == 0);
        if ok {
            out.push((n, d));
        }
    }
    Maps::List(out)
}

/// det of multiplication by F in F_p[x]/(G), G monic of degree 3.
fn norm_mod(g: &[u64], f: &[u64], p: u64) -> u64 {
    let d = g.len() - 1;
    let red = |a: &[u64]| -> Vec<u64> {
        let mut a = a.to_vec();
        for k in (d..a.len()).rev() {
            let t = a[k];
            if t != 0 {
                for j in 0..=d {
                    a[k - d + j] = (a[k - d + j] + p - t * g[j] % p) % p;
                }
            }
        }
        a.resize(d.max(a.len()), 0);
        a.truncate(d);
        a
    };
    let fr = red(f);
    let mut cols: Vec<Vec<u64>> = Vec::new();
    let mut xk = vec![0u64; d];
    xk[0] = 1;
    for _ in 0..d {
        let mut prod = pmul(&fr, &trim(xk.clone()), p);
        if prod.is_empty() {
            prod = vec![0];
        }
        cols.push(red(&prod));
        let mut nx = pmul(&trim(xk.clone()), &[0, 1], p);
        if nx.is_empty() {
            nx = vec![0];
        }
        xk = red(&nx);
    }
    let mut m: Vec<Vec<u64>> = (0..d).map(|i| (0..d).map(|j| cols[j][i]).collect()).collect();
    let mut det: i64 = 1;
    for c in 0..d {
        let pr = (c..d).find(|&i| m[i][c] % p != 0);
        let Some(pr) = pr else { return 0 };
        if pr != c {
            m.swap(c, pr);
            det = -det;
        }
        det = (det.rem_euclid(p as i64) * m[c][c] as i64) % p as i64;
        let iv = inv(m[c][c], p);
        for i in c + 1..d {
            let f = m[i][c] * iv % p;
            let mc = m[c].clone();
            m[i] = m[i].iter().zip(mc.iter()).map(|(&x, &y)| (x + p - f * y % p) % p).collect();
        }
    }
    det.rem_euclid(p as i64) as u64
}

/// Legendre symbols of prod_{g(x)=t0} F(x) over usable t0 in F_p.
pub fn prop4_symbols(n: &[u64], d: &[u64], f: &[u64], p: u64) -> Vec<i64> {
    let mut syms = Vec::new();
    for t0 in 0..p {
        let g: Vec<u64> = (0..4).map(|i| (n.get(i).copied().unwrap_or(0) + p - t0 * d.get(i).copied().unwrap_or(0) % p) % p).collect();
        let g = trim(g);
        if g.len() != 4 {
            continue;
        }
        let iv = inv(g[3], p);
        let g: Vec<u64> = g.iter().map(|&x| x * iv % p).collect();
        let dg: Vec<u64> = (1..4).map(|i| (i as u64 * g[i]) % p).collect();
        if pgcd(&g, &dg, p).len() != 1 {
            continue;
        }
        let v = norm_mod(&g, f, p);
        if v == 0 {
            continue;
        }
        syms.push(legendre(v as i64, p));
    }
    syms
}
