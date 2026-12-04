//! The degree-4 tower over Kb and the evaluation of the frozen S_L formula
//! (`fpeval.Tower`, `fpeval.eval_formula`), ported.

use crate::ff::*;
use crate::json::J;

pub type K2 = Quad<Kb>;
pub type K4 = Quad<K2>;
pub type E2 = (E, E);
pub type E4 = (E2, E2);

pub struct Tower {
    pub p: u64,
    pub k: Kb,
    pub k2: K2,
    pub k4: K4,
    pub n_f: u64,
    inv_n: E,
    m: E2,
    inv_m: E2,
    pub i4: E4,
    pub z8: E4,
}

impl Tower {
    /// `fb` low first, monic; `rng` draws the K2 nonsquare m (any nonsquare works:
    /// the value of S_L in F_p does not depend on it; gate G2/G4).
    pub fn new(p: u64, fb: &[u64], rng: &mut Rng) -> Self {
        let k = Kb::new(p, fb);
        let mut n = 2u64;
        while modpow(n, (p - 1) / 2, p) == 1 {
            n += 1;
        }
        let k2 = Quad { f: k.clone(), n: k.c(n as i64) };
        let m = loop {
            let mut a = [0u64; DMAX];
            let mut b = [0u64; DMAX];
            for i in 0..k.d {
                a[i] = rng.below(p);
                b[i] = rng.below(p);
            }
            let m = (a, b);
            if !k2.is_zero(&m) && !is_square(&k2, &m) {
                break m;
            }
        };
        let k4 = Quad { f: k2.clone(), n: m };
        let inv_n = inv(&k, &k.c(n as i64));
        let inv_m = inv(&k2, &m);
        let mut t = Tower { p, k, k2, k4, n_f: n, inv_n, m, inv_m, i4: Default::default(), z8: Default::default() };
        let minus1 = t.k.c(-1);
        let h = t.sqrt_k_to_k2(&minus1);
        t.i4 = t.k4.emb(&h); // sqrt(-1)
        t.z8 = t.sqrt_k2_to_k4(&h); // a primitive 8th root of unity
        t
    }

    pub fn sqrt_k_to_k2(&self, d: &E) -> E2 {
        let k = &self.k;
        let nf = k.c(self.n_f as i64);
        if is_square(k, d) {
            (tonelli(k, d, &nf), k.zero())
        } else {
            let dn = k.mul(d, &nf);
            let r = tonelli(k, &dn, &nf);
            (k.zero(), k.mul(&r, &self.inv_n))
        }
    }

    pub fn sqrt_k2_to_k4(&self, h: &E2) -> E4 {
        let k2 = &self.k2;
        if is_square(k2, h) {
            (tonelli(k2, h, &self.m), k2.zero())
        } else {
            let hm = k2.mul(h, &self.m);
            let r = tonelli(k2, &hm, &self.m);
            (k2.zero(), k2.mul(&r, &self.inv_m))
        }
    }

    pub fn fourth_root(&self, d: &E) -> E4 {
        let h = self.sqrt_k_to_k2(d);
        self.sqrt_k2_to_k4(&h)
    }

    pub fn check_fourth(&self, r: &E4, d: &E) -> bool {
        let r2 = self.k4.mul(r, r);
        self.k4.mul(&r2, &r2) == self.k4.emb(&self.k2.emb(d))
    }

    /// If v lies in F_p return it.
    pub fn in_fp(&self, v: &E4) -> Option<u64> {
        let ((a0, a1), (b0, b1)) = v;
        let z = self.k.zero();
        if *a1 == z && *b0 == z && *b1 == z && a0[1..].iter().all(|&x| x == 0) {
            Some(a0[0])
        } else {
            None
        }
    }
}

impl Default for Kb {
    fn default() -> Self {
        Kb { p: 3, d: 1, fb: [0; DMAX + 1] }
    }
}

pub struct Formula {
    pub pairs: Vec<(usize, usize)>,      // 28 pairs (i, j), i < j, of template labels
    pub factors: Vec<Vec<(usize, Vec<u8>)>>, // 18 factors; terms (zeta8 exponent, exponents over the 28 rho)
    pub l_subsets: Vec<Vec<usize>>,      // the template Lagrangian (report.L_subsets)
    pub kind: String,
}

impl Formula {
    pub fn load(path: &str) -> Self {
        let j = crate::json::parse(&std::fs::read_to_string(path).expect("formula file"));
        let pairs = j.get("pairs").unwrap().arr().iter().map(|x| (x.arr()[0].int() as usize, x.arr()[1].int() as usize)).collect::<Vec<_>>();
        assert_eq!(pairs.len(), 28);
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
                        let k = t.arr()[0].int() as usize;
                        let v: Vec<u8> = t.arr()[1].arr().iter().map(|e| e.int() as u8).collect();
                        assert!(v.len() == 28 && v.iter().all(|&e| e <= 2), "exponents must be 0, 1, 2");
                        (k, v)
                    })
                    .collect()
            })
            .collect::<Vec<_>>();
        let rep = j.get("report").unwrap();
        let l_subsets = rep.get("L_subsets").unwrap().arr().iter().map(|s| s.arr().iter().map(|x| x.int() as usize).collect()).collect();
        let kind = rep.get("kind").map(|k: &J| k.str().to_string()).unwrap_or_default();
        Formula { pairs, factors, l_subsets, kind }
    }
}

/// S(rho) with rho_ij a fourth root of e_j - e_i. `twist`: per-pair random power of i
/// (None = the canonical root of `fourth_root`), `z8pow`: zeta8 -> zeta8^z8pow.
pub fn eval_formula(t: &Tower, fm: &Formula, es: &[E; 8], twist: Option<&mut Rng>, z8pow: u32) -> E4 {
    let k4 = &t.k4;
    let mut ipows = vec![k4.one()];
    for _ in 0..3 {
        let l = *ipows.last().unwrap();
        ipows.push(k4.mul(&l, &t.i4));
    }
    let mut rng = twist;
    let mut rho = Vec::with_capacity(28);
    for &(i, j) in &fm.pairs {
        let d = t.k.sub(&es[j], &es[i]);
        let mut r = t.fourth_root(&d);
        assert!(t.check_fourth(&r, &d), "fourth root check");
        if let Some(g) = rng.as_deref_mut() {
            r = k4.mul(&r, &ipows[g.below(4) as usize]);
        }
        rho.push(r);
    }
    let z = pow(k4, &t.z8, z8pow as u128);
    let mut zp = vec![k4.one()];
    for _ in 0..7 {
        let l = *zp.last().unwrap();
        zp.push(k4.mul(&l, &z));
    }
    let sq: Vec<E4> = rho.iter().map(|r| k4.mul(r, r)).collect();
    let mut tot = k4.one();
    for fac in &fm.factors {
        let mut acc = k4.zero();
        for (kk, v) in fac {
            let mut term = zp[*kk];
            for (idx, &e) in v.iter().enumerate() {
                if e == 1 {
                    term = k4.mul(&term, &rho[idx]);
                } else if e == 2 {
                    term = k4.mul(&term, &sq[idx]);
                }
            }
            acc = k4.add(&acc, &term);
        }
        tot = k4.mul(&tot, &acc);
    }
    tot
}
