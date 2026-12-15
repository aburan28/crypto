use crate::curve::{Curve, Pt};
use crate::field::*;
use std::collections::{BTreeSet, HashMap};

/// Canonical root key: (1,y,0) for F_p roots, (2,u,v) for u+v*t in F_p2, t^2 = nu.
pub type Key = (u8, u64, u64);

#[derive(Clone, Copy, Debug)]
pub struct Lbl {
    pub pt: Pt,
    pub x: u64,
    pub u: u64,
    pub v: u64,
}

pub fn xof(pt: Pt) -> u64 {
    match pt {
        Pt::A(x, _) => x,
        Pt::O => panic!("x of infinity"),
    }
}

/// Coefficients (A,B,C) of S_3(x1,x2,Y) = A Y^2 + B Y + C (protocol formula).
pub fn s3_coeffs(f: &F, a: u64, b: u64, x1: u64, x2: u64) -> (u64, u64, u64) {
    let s = f.add(x1, x2);
    let pr = f.mul(x1, x2);
    let big_a = f.sq(f.sub(x1, x2));
    let t = f.add(pr, a);
    let two_b = f.add(b, b);
    let inner = f.add(f.mul(s, t), two_b);
    let big_b = f.neg(f.add(inner, inner));
    let four_b = f.add(two_b, two_b);
    let big_c = f.sub(f.sq(f.sub(pr, a)), f.mul(four_b, s));
    (big_a, big_b, big_c)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    TwoFp,
    Double,
    Irreducible,
}

#[derive(Clone, Debug)]
pub struct Roots {
    pub kind: Kind,
    pub keys: Vec<Key>,
    pub disc: u64,
}

pub fn pair_roots(f: &F, nu: u64, a: u64, b: u64, x1: u64, x2: u64) -> Roots {
    assert!(x1 != x2);
    let (ca, cb, cc) = s3_coeffs(f, a, b, x1, x2);
    let two_a = f.add(ca, ca);
    let four_ac = f.mul(f.add(two_a, two_a), cc);
    let disc = f.sub(f.sq(cb), four_ac);
    let den = f.inv(two_a);
    let nb = f.neg(cb);
    if disc == 0 {
        let y = f.mul(nb, den);
        return Roots { kind: Kind::Double, keys: vec![(1, y, 0)], disc };
    }
    if f.legendre(disc) == 1 {
        let s = f.sqrt(disc, nu).expect("square discriminant");
        let y1 = f.mul(f.add(nb, s), den);
        let y2 = f.mul(f.sub(nb, s), den);
        let mut keys = vec![(1u8, y1, 0u64), (1, y2, 0)];
        keys.sort();
        return Roots { kind: Kind::TwoFp, keys, disc };
    }
    let ratio = f.mul(disc, f.inv(nu));
    let k = f.sqrt(ratio, nu).expect("disc/nu is square");
    let u = f.mul(nb, den);
    let v = f.mul(k, den);
    let mv = f.neg(v);
    let mut keys = vec![(2u8, u, v), (2, u, mv)];
    keys.sort();
    Roots { kind: Kind::Irreducible, keys, disc }
}

pub fn sign_patterns() -> [[i8; 4]; 8] {
    let mut out = [[1i8; 4]; 8];
    for m in 0..8usize {
        for k in 0..3 {
            out[m][k + 1] = if (m >> k) & 1 == 1 { -1 } else { 1 };
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct Relation {
    pub tuple: [usize; 4],
    pub eps: [i8; 4],
    pub a: u64,
    pub b: u64,
    pub informative: bool,
    pub d: Option<u64>,
}

/// Group-only check of all eight sign patterns for one cross tuple.
pub fn check_tuple(curve: &Curve, base: &[Lbl], tuple: [usize; 4], r: u64, out: &mut Vec<Relation>) {
    for eps in sign_patterns() {
        let mut acc = Pt::O;
        for k in 0..4 {
            let p = base[tuple[k]].pt;
            let term = if eps[k] == 1 { p } else { curve.neg(p) };
            acc = curve.add(acc, term);
        }
        if acc == Pt::O {
            let (a, b) = label_sums(base, tuple, eps, r);
            let informative = b != 0;
            let d = if informative { Some(lmul(lneg(a, r), linv(b, r), r)) } else { None };
            out.push(Relation { tuple, eps, a, b, informative, d });
        }
    }
}

pub fn label_sums(base: &[Lbl], tuple: [usize; 4], eps: [i8; 4], r: u64) -> (u64, u64) {
    let mut a = 0u64;
    let mut b = 0u64;
    for k in 0..4 {
        let l = base[tuple[k]];
        if eps[k] == 1 {
            a = ladd(a, l.u, r);
            b = ladd(b, l.v, r);
        } else {
            a = lsub(a, l.u, r);
            b = lsub(b, l.v, r);
        }
    }
    (a, b)
}

pub struct JoinOut {
    pub tab_side34: usize,
    pub keys12: usize,
    pub matched_keys: BTreeSet<Key>,
    pub candidates: usize,
    pub match_events: usize,
    pub tuples_checked: usize,
    pub relations: Vec<Relation>,
    pub table_cost: Counts,
    pub check_cost: Counts,
}

pub fn join(curve: &Curve, nu: u64, base: &[Lbl], parts: &[Vec<usize>; 4], r: u64) -> JoinOut {
    let f = curve.f;
    let (a, b) = (curve.a, curve.b);
    let c0 = snap();
    let mut tab: HashMap<Key, Vec<(usize, usize)>> = HashMap::new();
    let mut tab_side34 = 0usize;
    for &i3 in &parts[2] {
        for &i4 in &parts[3] {
            let rt = pair_roots(&f, nu, a, b, base[i3].x, base[i4].x);
            for k in rt.keys {
                bump(PROBE);
                tab.entry(k).or_default().push((i3, i4));
                tab_side34 += 1;
            }
        }
    }
    let mut keys12 = 0usize;
    let mut matched = BTreeSet::new();
    let mut cand: BTreeSet<[usize; 4]> = BTreeSet::new();
    let mut events = 0usize;
    for &i1 in &parts[0] {
        for &i2 in &parts[1] {
            let rt = pair_roots(&f, nu, a, b, base[i1].x, base[i2].x);
            for k in rt.keys {
                keys12 += 1;
                bump(PROBE);
                if let Some(list) = tab.get(&k) {
                    matched.insert(k);
                    for &(i3, i4) in list {
                        cand.insert([i1, i2, i3, i4]);
                        events += 1;
                    }
                }
            }
        }
    }
    let table_cost = since(&c0);
    let c1 = snap();
    let mut relations = Vec::new();
    for t in &cand {
        check_tuple(curve, base, *t, r, &mut relations);
    }
    let check_cost = since(&c1);
    JoinOut {
        tab_side34,
        keys12,
        matched_keys: matched,
        candidates: cand.len(),
        match_events: events,
        tuples_checked: cand.len() * 8,
        relations,
        table_cost,
        check_cost,
    }
}

/// Exhaustive affine oracle over V1xV2xV3xV4 and all eight signs.
pub fn oracle(curve: &Curve, base: &[Lbl], parts: &[Vec<usize>; 4], r: u64) -> Vec<Relation> {
    let mut rels = Vec::new();
    for &i1 in &parts[0] {
        for &i2 in &parts[1] {
            for &i3 in &parts[2] {
                for &i4 in &parts[3] {
                    check_tuple(curve, base, [i1, i2, i3, i4], r, &mut rels);
                }
            }
        }
    }
    rels
}

pub fn e2_mul(f: &F, nu: u64, x: (u64, u64), y: (u64, u64)) -> (u64, u64) {
    (
        f.add(f.mul(x.0, y.0), f.mul(nu, f.mul(x.1, y.1))),
        f.add(f.mul(x.0, y.1), f.mul(x.1, y.0)),
    )
}

/// Evaluate A Y^2 + B Y + C at Y in F_p2.
pub fn e2_eval(f: &F, nu: u64, c: (u64, u64, u64), y: (u64, u64)) -> (u64, u64) {
    let y2 = e2_mul(f, nu, y, y);
    let t1 = (f.mul(c.0, y2.0), f.mul(c.0, y2.1));
    let t2 = (f.mul(c.1, y.0), f.mul(c.1, y.1));
    (f.add(f.add(t1.0, t2.0), c.2), f.add(t1.1, t2.1))
}

fn det_mod(f: &F, mut m: [[u64; 4]; 4]) -> u64 {
    let mut det = 1u64;
    for col in 0..4 {
        let piv = (col..4).find(|&row| m[row][col] != 0);
        match piv {
            None => return 0,
            Some(pr) => {
                if pr != col {
                    m.swap(pr, col);
                    det = f.neg(det);
                }
                det = f.mul(det, m[col][col]);
                let inv = f.inv(m[col][col]);
                for row in col + 1..4 {
                    if m[row][col] != 0 {
                        let factor = f.mul(m[row][col], inv);
                        for c in col..4 {
                            m[row][c] = f.sub(m[row][c], f.mul(factor, m[col][c]));
                        }
                    }
                }
            }
        }
    }
    det
}

/// Exact common-root test: Sylvester resultant of the two quadratics in Y.
pub fn resultant_zero(f: &F, c1: (u64, u64, u64), c2: (u64, u64, u64)) -> bool {
    let m = [
        [c1.0, c1.1, c1.2, 0],
        [0, c1.0, c1.1, c1.2],
        [c2.0, c2.1, c2.2, 0],
        [0, c2.0, c2.1, c2.2],
    ];
    det_mod(f, m) == 0
}
