//! Kernel bookkeeping (fpeval.py normset / lag_key / sigma_table, run.py stable_keys) and the
//! frozen formula, written from the specification. Subsets of {0..7} are u8 bitmasks.

use crate::field::*;
use crate::json::J;
use crate::rng::SplitMix64;
use std::collections::HashMap;

pub fn mask_elems(m: u8) -> Vec<u8> {
    (0..8u8).filter(|i| (m >> i) & 1 == 1).collect()
}

/// normset: of S and its complement, the one minimal by (len, sorted elements).
pub fn normset(m: u8) -> u8 {
    let c = !m;
    let a = (mask_elems(m).len(), mask_elems(m));
    let b = (mask_elems(c).len(), mask_elems(c));
    if a <= b {
        m
    } else {
        c
    }
}

/// lag_key: the set of normalised subsets, as a sorted, de-duplicated vector of masks.
pub fn lag_key(subsets: &[u8]) -> Vec<u8> {
    let mut v: Vec<u8> = subsets.iter().map(|&m| normset(m)).collect();
    v.sort();
    v.dedup();
    v
}

pub fn apply_perm(sig: &[u8; 8], m: u8) -> u8 {
    let mut o = 0u8;
    for i in 0..8 {
        if (m >> i) & 1 == 1 {
            o |= 1 << sig[i];
        }
    }
    o
}

/// The ordering key of run.py: sorted(sorted(s) for s in key).
pub fn order_key(key: &[u8]) -> Vec<Vec<u8>> {
    let mut v: Vec<Vec<u8>> = key.iter().map(|&m| mask_elems(m)).collect();
    v.sort();
    v
}

pub fn next_permutation(a: &mut [u8; 8]) -> bool {
    let n = a.len();
    let mut i = n - 1;
    while i > 0 && a[i - 1] >= a[i] {
        i -= 1;
    }
    if i == 0 {
        return false;
    }
    let mut j = n - 1;
    while a[j] <= a[i - 1] {
        j -= 1;
    }
    a.swap(i - 1, j);
    a[i..].reverse();
    true
}

pub struct KernelTable {
    /// key -> all permutations (lexicographic order) with lag_key(sigma(L_subsets)) = key
    pub classes: HashMap<Vec<u8>, Vec<[u8; 8]>>,
    /// the two Frobenius-stable keys in kernel-index order (L = 0, 1)
    pub stable: Vec<Vec<u8>>,
    /// the first key, in order_key order, that is not stable (control NC-S2)
    pub nonstable_first: Vec<u8>,
    pub nperm: usize,
}

pub const FROB: [u8; 8] = [1, 2, 3, 4, 5, 6, 0, 7];

pub fn build_table(l_subsets: &[u8]) -> KernelTable {
    let mut classes: HashMap<Vec<u8>, Vec<[u8; 8]>> = HashMap::new();
    let mut sig = [0u8, 1, 2, 3, 4, 5, 6, 7];
    let mut nperm = 0usize;
    loop {
        nperm += 1;
        let imgs: Vec<u8> = l_subsets.iter().map(|&s| apply_perm(&sig, s)).collect();
        classes.entry(lag_key(&imgs)).or_default().push(sig);
        if !next_permutation(&mut sig) {
            break;
        }
    }
    let mut keys: Vec<Vec<u8>> = classes.keys().cloned().collect();
    keys.sort_by_key(|k| order_key(k));
    let mut stable = Vec::new();
    let mut nonstable_first = Vec::new();
    for k in &keys {
        let imgs: Vec<u8> = k.iter().map(|&s| apply_perm(&FROB, s)).collect();
        if lag_key(&imgs) == *k {
            stable.push(k.clone());
        } else if nonstable_first.is_empty() {
            nonstable_first = k.clone();
        }
    }
    KernelTable { classes, stable, nonstable_first, nperm }
}

#[derive(Clone)]
pub struct Formula {
    pub factors: Vec<Vec<(u8, [u8; 28])>>,
    pub l_subsets: Vec<u8>,
}

pub fn load_formula(j: &J) -> Formula {
    let pairs = j.get("pairs").arr();
    assert!(pairs.len() == 28);
    let mut idx = 0;
    for a in 0..8i64 {
        for b in (a + 1)..8 {
            assert!(pairs[idx].arr()[0].i64() == a && pairs[idx].arr()[1].i64() == b, "pairs not lexicographic");
            idx += 1;
        }
    }
    let mut l_subsets = Vec::new();
    for s in j.get("report").get("L_subsets").arr() {
        let mut m = 0u8;
        for e in s.arr() {
            m |= 1 << e.i64();
        }
        l_subsets.push(m);
    }
    let mut factors = Vec::new();
    for fp in j.get("formula").arr() {
        let mut terms = Vec::new();
        for t in fp.get("terms").arr() {
            let k = t.arr()[0].i64();
            assert!((0..8).contains(&k), "zeta8 exponent out of range");
            let mut v = [0u8; 28];
            let va = t.arr()[1].arr();
            assert!(va.len() == 28);
            for (i, x) in va.iter().enumerate() {
                let e = x.i64();
                assert!((0..=2).contains(&e), "rho exponent not in 0..2 (fpeval.py would ignore it)");
                v[i] = e as u8;
            }
            terms.push((k as u8, v));
        }
        factors.push(terms);
    }
    assert!(factors.len() == 18, "formula must have 18 factors");
    Formula { factors, l_subsets }
}

#[derive(Clone, Copy, PartialEq)]
pub enum SigmaMode {
    First,
    Last,
    Random,
}

/// S_L for branch values es[0..8] (fpeval.py eval_formula). `z8pow` odd; fourth roots are multiplied by a
/// random power of i4 drawn from `rng`. Returns the K4 value and the number of fourth roots verified.
pub fn eval_formula(t: &Tower, fm: &Formula, es: &[KE; 8], z8pow: u32, rng: &mut SplitMix64) -> (K4E, u64) {
    let k4 = &t.k4;
    let kb = t.kb();
    let one = k4.one();
    let mut ipows = vec![one.clone()];
    for _ in 0..3 {
        let l = ipows.last().unwrap().clone();
        ipows.push(k4.mul(&l, &t.i4));
    }
    let mut rho: Vec<K4E> = Vec::with_capacity(28);
    let mut checked = 0u64;
    for i in 0..8 {
        for j in (i + 1)..8 {
            let d = kb.sub(&es[j], &es[i]);
            let r = t.fourth_root(&d); // asserts r^4 = d
            checked += 1;
            let a = rng.below(4) as usize;
            rho.push(k4.mul(&r, &ipows[a]));
        }
    }
    let z = pow(k4, &t.z8, z8pow as u128);
    let mut zp = vec![one.clone()];
    for _ in 0..7 {
        let l = zp.last().unwrap().clone();
        zp.push(k4.mul(&l, &z));
    }
    let sq: Vec<K4E> = rho.iter().map(|r| k4.mul(r, r)).collect();
    let mut tot = one;
    for fp in &fm.factors {
        let mut acc = k4.zero();
        for (k, v) in fp {
            let mut term = zp[*k as usize].clone();
            for idx in 0..28 {
                match v[idx] {
                    0 => {}
                    1 => term = k4.mul(&term, &rho[idx]),
                    2 => term = k4.mul(&term, &sq[idx]),
                    _ => unreachable!(),
                }
            }
            acc = k4.add(&acc, &term);
        }
        tot = k4.mul(&tot, &acc);
    }
    (tot, checked)
}
