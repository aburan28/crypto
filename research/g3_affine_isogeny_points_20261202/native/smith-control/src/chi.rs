//! Copied from native/chi18 (unchanged logic): formula loader, chi_18 evaluator, sigma table, septic generator.
use crate::field::*;
use crate::json;
use std::collections::BTreeMap;
use std::fs;


pub struct Formula {
    pub pairs: Vec<(usize, usize)>,
    pub factors: Vec<Vec<(usize, Vec<u8>)>>, // factor -> terms (zeta8 power, exponent vector)
    pub l_subsets: Vec<Vec<usize>>,
}

pub fn load_formula(path: &str) -> Formula {
    let j = json::parse(&fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}")));
    let pairs = j
        .get("pairs")
        .unwrap()
        .arr()
        .iter()
        .map(|x| (x.arr()[0].i64() as usize, x.arr()[1].i64() as usize))
        .collect();
    let factors = j
        .get("formula")
        .unwrap()
        .arr()
        .iter()
        .map(|fp| {
            fp.get("terms")
                .unwrap()
                .arr()
                .iter()
                .map(|t| {
                    let k = t.arr()[0].i64() as usize;
                    let v = t.arr()[1].arr().iter().map(|e| e.i64() as u8).collect();
                    (k, v)
                })
                .collect()
        })
        .collect();
    let l_subsets = j
        .get("report")
        .unwrap()
        .get("L_subsets")
        .unwrap()
        .arr()
        .iter()
        .map(|s| s.arr().iter().map(|x| x.i64() as usize).collect())
        .collect();
    Formula { pairs, factors, l_subsets }
}

/// S(rho) with rho_ij a fourth root of e_j - e_i (optionally multiplied by a random power of i).
pub fn eval_formula(t: &Tower, fm: &Formula, es: &[K], rng: Option<&mut Rng>, z8pow: u32) -> K4E {
    let k4 = &t.k4;
    let mut ipows = vec![k4.one()];
    for _ in 0..3 {
        let l = ipows.last().unwrap().clone();
        ipows.push(k4.mul(&l, &t.i4));
    }
    let mut rng = rng;
    let mut rho: Vec<K4E> = Vec::new();
    for &(i, j) in &fm.pairs {
        let d = t.kb().sub(&es[j], &es[i]);
        let mut r = t.fourth_root(&d);
        if let Some(g) = rng.as_deref_mut() {
            r = k4.mul(&r, &ipows[g.below(4) as usize]);
        }
        rho.push(r);
    }
    let z = k4.pow(&t.z8, z8pow as u128);
    let mut zp = vec![k4.one()];
    for _ in 0..7 {
        let l = zp.last().unwrap().clone();
        zp.push(k4.mul(&l, &z));
    }
    let sq: Vec<K4E> = rho.iter().map(|r| k4.mul(r, r)).collect();
    let mut tot = k4.one();
    for factor in &fm.factors {
        let mut acc = k4.zero();
        for (k, v) in factor {
            let mut term = zp[*k].clone();
            for (idx, e) in v.iter().enumerate() {
                if *e == 1 {
                    term = k4.mul(&term, &rho[idx]);
                } else if *e == 2 {
                    term = k4.mul(&term, &sq[idx]);
                }
            }
            acc = k4.add(&acc, &term);
        }
        tot = k4.mul(&tot, &acc);
    }
    tot
}

/// If v (in K4) lies in F_p, its integer value.
pub fn in_fp(t: &Tower, v: &K4E) -> Option<i64> {
    let kb = t.kb();
    let ((a0, a1), (b0, b1)) = v;
    if kb.is_zero(a1) && kb.is_zero(b0) && kb.is_zero(b1) && a0[1..].iter().all(|x| *x == 0) {
        Some(a0[0] as i64)
    } else {
        None
    }
}

// ---------------------------------------------------------------- relabelling

pub fn normset(s: &[usize]) -> Vec<usize> {
    let mut a: Vec<usize> = s.to_vec();
    a.sort();
    let mut c: Vec<usize> = (0..8).filter(|x| !a.contains(x)).collect();
    c.sort();
    if (a.len(), &a) <= (c.len(), &c) {
        a
    } else {
        c
    }
}

pub fn lag_key(subsets: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut v: Vec<Vec<usize>> = subsets.iter().map(|s| normset(s)).collect();
    v.sort();
    v.dedup();
    v
}

/// All permutations of 0..8 in lexicographic order (as itertools.permutations).
pub fn permutations8() -> Vec<[usize; 8]> {
    let mut out = Vec::with_capacity(40320);
    let mut a = [0usize, 1, 2, 3, 4, 5, 6, 7];
    loop {
        out.push(a);
        // next lexicographic permutation
        let mut i = 6isize;
        while i >= 0 && a[i as usize] >= a[i as usize + 1] {
            i -= 1;
        }
        if i < 0 {
            break;
        }
        let mut j = 7usize;
        while a[j] <= a[i as usize] {
            j -= 1;
        }
        a.swap(i as usize, j);
        a[(i as usize + 1)..].reverse();
    }
    out
}

/// sigma table: lag_key(sigma(L*)) -> sigmas in lexicographic order.
pub fn sigma_table(l: &[Vec<usize>], perms: &[[usize; 8]]) -> BTreeMap<Vec<Vec<usize>>, Vec<[usize; 8]>> {
    let mut tab: BTreeMap<Vec<Vec<usize>>, Vec<[usize; 8]>> = BTreeMap::new();
    for sig in perms {
        let img: Vec<Vec<usize>> = l.iter().map(|s| s.iter().map(|&i| sig[i]).collect()).collect();
        tab.entry(lag_key(&img)).or_default().push(*sig);
    }
    tab
}


pub fn polmod_trim(a: &mut Vec<u64>) {
    while a.len() > 1 && *a.last().unwrap() == 0 {
        a.pop();
    }
}

fn inv_mod(a: u64, p: u64) -> u64 {
    pow_mod(a, p - 2, p)
}

/// Remainder of a by b over F_p (b nonzero).
fn pol_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    polmod_trim(&mut r);
    let mut bb = b.to_vec();
    polmod_trim(&mut bb);
    let lead_inv = inv_mod(*bb.last().unwrap(), p);
    while r.len() >= bb.len() && !(r.len() == 1 && r[0] == 0) {
        let c = (*r.last().unwrap() as u128 * lead_inv as u128 % p as u128) as u64;
        let shift = r.len() - bb.len();
        for i in 0..bb.len() {
            let sub = (bb[i] as u128 * c as u128 % p as u128) as u64;
            r[shift + i] = (r[shift + i] + p - sub) % p;
        }
        polmod_trim(&mut r);
        if r.len() < bb.len() {
            break;
        }
    }
    r
}

fn pol_gcd_degree(a: &[u64], b: &[u64], p: u64) -> usize {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    polmod_trim(&mut x);
    polmod_trim(&mut y);
    while !(y.len() == 1 && y[0] == 0) {
        let r = pol_rem(&x, &y, p);
        x = y;
        y = r;
        polmod_trim(&mut y);
    }
    x.len() - 1
}

/// Rabin test for a monic septic: f irreducible iff z^(p^7) = z mod f and gcd(z^p - z, f) = 1
/// (the degree 7 is prime, so these two conditions suffice).
pub fn is_irreducible_septic(f8: &[i64], p: u64) -> bool {
    let kb = Kb::new(p, f8);
    let mut z = kb.zero();
    z[1] = 1;
    if kb.pow(&z, kb.q) != z {
        return false;
    }
    let zp = kb.pow(&z, p as u128);
    let d = kb.sub(&zp, &z);
    let mut g: Vec<u64> = d.to_vec();
    polmod_trim(&mut g);
    if g.len() == 1 && g[0] == 0 {
        return false;
    }
    let fv: Vec<u64> = f8.iter().map(|x| x.rem_euclid(p as i64) as u64).collect();
    pol_gcd_degree(&fv, &g, p) == 0
}

pub fn random_irreducible_septic(rng: &mut Rng, p: u64) -> Vec<i64> {
    loop {
        let mut f: Vec<i64> = (0..7).map(|_| rng.below(p) as i64).collect();
        f.push(1);
        if f[0] != 0 && is_irreducible_septic(&f, p) {
            return f;
        }
    }
}

// ---------------------------------------------------------------- counting

