//! Re-implementation (Rust, from scratch) of the lab's quartic-model builder for an
//! affine-type (2,2,2) kernel, following research/g3_affine_isogeny_20261123/{fpquartic,build}.py
//! as SPECIFICATION. The formula tables (prod_001000, jacobi, riemann_rel) are the lab's.
//! Nothing here evaluates an isogeny on points or divisors: only theta-null values of the
//! codomain from the branch points, a Riemann quartic, and Galois descent.

use crate::field::{Ctx, El};
use crate::polyk;
use crate::util::{parse_json, Rng, J};
use std::collections::HashMap;

pub const NK: usize = 56;
pub type K = Ctx<NK>;
pub type E = El<NK>;

// ---------------------------------------------------------------- characteristics
// A characteristic (a;b), a,b in F_2^3, is the 6-bit code (a0 a1 a2 b0 b1 b2) read MSB first,
// which is the order of itertools.product((0,1), repeat=3) used by the lab.

pub fn q_of(c: u8) -> u8 {
    ((((c >> 3) & 7) & (c & 7)).count_ones() & 1) as u8
}
pub fn code_of(j: &J) -> u8 {
    let a = j.arr()[0].arr();
    let b = j.arr()[1].arr();
    let mut v = 0u8;
    for t in a.iter().chain(b.iter()) {
        v = (v << 1) | (t.i64() as u8);
    }
    v
}

pub struct Tables {
    pub pairs: Vec<(usize, usize)>,
    pub prods: Vec<(usize, Vec<(usize, Vec<u8>)>)>, // (key a*64+b1*8+b2, terms (zeta power, exponents))
    pub jac: HashMap<u32, ([u8; 5], i8)>,
    pub rels: Vec<([[u8; 4]; 3], i8, i8)>,
    pub even: Vec<u8>,
    pub odd: Vec<u8>,
    pub aronhold: Vec<[u8; 7]>,
}

pub fn load_tables(dir: &str) -> Tables {
    let rd = |n: &str| std::fs::read_to_string(format!("{dir}/{n}")).unwrap_or_else(|e| panic!("{dir}/{n}: {e}"));
    let pj = parse_json(&rd("prod_001000.json"));
    let pairs: Vec<(usize, usize)> = pj.at("pairs").arr().iter().map(|x| (x.arr()[0].i64() as usize, x.arr()[1].i64() as usize)).collect();
    let tri = |j: &J| -> usize {
        let mut v = 0usize;
        for t in j.arr() {
            v = (v << 1) | t.i64() as usize;
        }
        v
    };
    let mut prods = vec![];
    for d in pj.at("products").arr() {
        let key = tri(d.at("a")) * 64 + tri(d.at("b1")) * 8 + tri(d.at("b2"));
        let terms: Vec<(usize, Vec<u8>)> = d
            .at("terms")
            .arr()
            .iter()
            .map(|t| (t.arr()[0].i64() as usize, t.arr()[1].arr().iter().map(|e| e.i64() as u8).collect()))
            .collect();
        for (_, v) in &terms {
            assert!(v.len() == pairs.len());
        }
        prods.push((key, terms));
    }
    let jj = parse_json(&rd("jacobi.json"));
    let mut jac = HashMap::new();
    for e in jj.arr() {
        let tr = e.arr()[0].arr();
        let mut cs: Vec<u8> = tr.iter().map(code_of).collect();
        cs.sort();
        let es = e.arr()[1].arr();
        assert!(es.len() == 5);
        let mut e5 = [0u8; 5];
        for (i, x) in es.iter().enumerate() {
            e5[i] = code_of(x);
        }
        let key = ((cs[0] as u32) << 12) | ((cs[1] as u32) << 6) | cs[2] as u32;
        let prev = jac.insert(key, (e5, e.arr()[2].i64() as i8));
        assert!(prev.is_none(), "duplicate jacobi triple");
    }
    let rj = parse_json(&rd("riemann_rel.json"));
    let mut rels = vec![];
    for e in rj.arr() {
        let ks = e.arr()[0].arr();
        assert!(ks.len() == 3);
        let mut k3 = [[0u8; 4]; 3];
        for (i, k) in ks.iter().enumerate() {
            assert!(k.arr().len() == 4);
            for (j, c) in k.arr().iter().enumerate() {
                k3[i][j] = code_of(c);
            }
        }
        let ss = e.arr()[1].arr();
        rels.push((k3, ss[0].i64() as i8, ss[1].i64() as i8));
    }
    let even: Vec<u8> = (0..64u8).filter(|&c| q_of(c) == 0).collect();
    let odd: Vec<u8> = (0..64u8).filter(|&c| q_of(c) == 1).collect();
    assert!(even.len() == 36 && odd.len() == 28);
    // all Aronhold sets: 7 odd characteristics with every triple azygetic (sum even)
    let mut aron: Vec<[u8; 7]> = vec![];
    fn bt(odd: &[u8], cur: &mut Vec<u8>, start: usize, out: &mut Vec<[u8; 7]>) {
        if cur.len() == 7 {
            let mut a = [0u8; 7];
            a.copy_from_slice(cur);
            out.push(a);
            return;
        }
        for k in start..odd.len() {
            let m = odd[k];
            let mut ok = true;
            for i in 0..cur.len() {
                for j in (i + 1)..cur.len() {
                    if q_of(cur[i] ^ cur[j] ^ m) != 0 {
                        ok = false;
                    }
                }
            }
            if ok {
                cur.push(m);
                bt(odd, cur, k + 1, out);
                cur.pop();
            }
        }
    }
    bt(&odd, &mut vec![], 0, &mut aron);
    Tables { pairs, prods, jac, rels, even, odd, aronhold: aron }
}

// ---------------------------------------------------------------- Lagrangian keys and sigma table

pub type Key = Vec<Vec<usize>>;

fn normset(s: &[usize]) -> Vec<usize> {
    let mut a = s.to_vec();
    a.sort();
    let mut c: Vec<usize> = (0..8).filter(|x| !a.contains(x)).collect();
    c.sort();
    if (a.len(), &a) <= (c.len(), &c) {
        a
    } else {
        c
    }
}
pub fn lag_key(subsets: &[Vec<usize>]) -> Key {
    let mut v: Vec<Vec<usize>> = subsets.iter().map(|s| normset(s)).collect();
    v.sort();
    v.dedup();
    v
}

pub fn perms8() -> Vec<[usize; 8]> {
    let mut out = Vec::with_capacity(40320);
    let mut a = [0usize, 1, 2, 3, 4, 5, 6, 7];
    loop {
        out.push(a);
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

pub struct Sig {
    pub table: HashMap<Key, Vec<[usize; 8]>>,
    pub stable: Vec<Key>, // Frobenius-stable keys, sorted: index = census kernel index L
}

pub fn load_sigma(formula_json: &str) -> Sig {
    let j = parse_json(&std::fs::read_to_string(formula_json).unwrap_or_else(|e| panic!("{formula_json}: {e}")));
    let ls: Vec<Vec<usize>> = j.at("report").at("L_subsets").arr().iter().map(|s| s.arr().iter().map(|x| x.i64() as usize).collect()).collect();
    let mut table: HashMap<Key, Vec<[usize; 8]>> = HashMap::new();
    for sg in perms8() {
        let img: Vec<Vec<usize>> = ls.iter().map(|s| s.iter().map(|&i| sg[i]).collect()).collect();
        table.entry(lag_key(&img)).or_default().push(sg);
    }
    assert!(table.len() == 30, "expected 30 affine Lagrangians, got {}", table.len());
    let perm = [1usize, 2, 3, 4, 5, 6, 0, 7];
    let mut stable: Vec<Key> = table
        .keys()
        .filter(|k| {
            let img: Vec<Vec<usize>> = k.iter().map(|s| s.iter().map(|&i| perm[i]).collect()).collect();
            lag_key(&img) == **k
        })
        .cloned()
        .collect();
    stable.sort();
    assert!(stable.len() == 2, "expected 2 stable affine Lagrangians, got {}", stable.len());
    Sig { table, stable }
}

// ---------------------------------------------------------------- homogeneous polynomials in 3 variables over K

pub struct Monos {
    pub list: Vec<Vec<[usize; 3]>>,
    idx: Vec<Vec<Vec<usize>>>, // idx[d][a][b]
}
impl Monos {
    pub fn new() -> Self {
        let mut list = vec![];
        let mut idx = vec![];
        for d in 0..=4usize {
            let mut l = vec![];
            let mut ix = vec![vec![usize::MAX; d + 1]; d + 1];
            for a in 0..=d {
                for b in 0..=(d - a) {
                    ix[a][b] = l.len();
                    l.push([a, b, d - a - b]);
                }
            }
            list.push(l);
            idx.push(ix);
        }
        Monos { list, idx }
    }
    pub fn at(&self, d: usize, e: [usize; 3]) -> usize {
        self.idx[d][e[0]][e[1]]
    }
}

#[derive(Clone)]
pub struct Hp {
    pub d: usize,
    pub c: Vec<E>,
}

pub fn hp_zero(k: &K, m: &Monos, d: usize) -> Hp {
    Hp { d, c: vec![k.zero(); m.list[d].len()] }
}
pub fn hp_lin(k: &K, m: &Monos, v: &[E; 3]) -> Hp {
    let mut h = hp_zero(k, m, 1);
    for t in 0..3 {
        let mut e = [0usize; 3];
        e[t] = 1;
        h.c[m.at(1, e)] = v[t];
    }
    h
}
pub fn hp_mul(k: &K, m: &Monos, a: &Hp, b: &Hp) -> Hp {
    let d = a.d + b.d;
    assert!(d <= 4);
    let mut r = hp_zero(k, m, d);
    for (i, ea) in m.list[a.d].iter().enumerate() {
        if k.is_zero(&a.c[i]) {
            continue;
        }
        for (j, eb) in m.list[b.d].iter().enumerate() {
            if k.is_zero(&b.c[j]) {
                continue;
            }
            let t = k.mul(&a.c[i], &b.c[j]);
            let ix = m.at(d, [ea[0] + eb[0], ea[1] + eb[1], ea[2] + eb[2]]);
            r.c[ix] = k.add(&r.c[ix], &t);
        }
    }
    r
}
pub fn hp_add(k: &K, a: &Hp, b: &Hp) -> Hp {
    assert!(a.d == b.d);
    Hp { d: a.d, c: a.c.iter().zip(&b.c).map(|(x, y)| k.add(x, y)).collect() }
}
pub fn hp_sub(k: &K, a: &Hp, b: &Hp) -> Hp {
    assert!(a.d == b.d);
    Hp { d: a.d, c: a.c.iter().zip(&b.c).map(|(x, y)| k.sub(x, y)).collect() }
}
pub fn hp_scale(k: &K, a: &Hp, s: &E) -> Hp {
    Hp { d: a.d, c: a.c.iter().map(|x| k.mul(x, s)).collect() }
}
/// F(P Y): X_s = sum_t P[s][t] Y_t.
pub fn hp_subst(k: &K, m: &Monos, f: &Hp, pm: &[[E; 3]; 3]) -> Hp {
    let lf: Vec<Hp> = (0..3).map(|s| hp_lin(k, m, &pm[s])).collect();
    let mut out = hp_zero(k, m, f.d);
    for (i, e) in m.list[f.d].iter().enumerate() {
        if k.is_zero(&f.c[i]) {
            continue;
        }
        let mut term = hp_zero(k, m, 0);
        term.c[0] = f.c[i];
        for s in 0..3 {
            for _ in 0..e[s] {
                term = hp_mul(k, m, &term, &lf[s]);
            }
        }
        out = hp_add(k, &out, &term);
    }
    out
}
pub fn hp_frob(k: &K, f: &Hp) -> Hp {
    Hp { d: f.d, c: f.c.iter().map(|x| k.frob(x)).collect() }
}
/// lam with G = lam F, if G is proportional to F (same support).
pub fn hp_proportional(k: &K, f: &Hp, g: &Hp) -> Option<E> {
    let k0 = f.c.iter().position(|x| !k.is_zero(x))?;
    for i in 0..f.c.len() {
        if k.is_zero(&f.c[i]) != k.is_zero(&g.c[i]) {
            return None;
        }
    }
    let lam = k.mul(&g.c[k0], &k.inv(&f.c[k0]));
    for i in 0..f.c.len() {
        if g.c[i] != k.mul(&lam, &f.c[i]) {
            return None;
        }
    }
    Some(lam)
}

// ---------------------------------------------------------------- linear algebra over K

type Mat = Vec<Vec<E>>;

pub fn solve(k: &K, m: &Mat, b: &Mat) -> Option<Mat> {
    let n = m.len();
    let r = b[0].len();
    let mut a: Vec<Vec<E>> = (0..n).map(|i| m[i].iter().chain(b[i].iter()).cloned().collect()).collect();
    for col in 0..n {
        let piv = (col..n).find(|&i| !k.is_zero(&a[i][col]))?;
        a.swap(col, piv);
        let iv = k.inv(&a[col][col]);
        for x in a[col].iter_mut() {
            *x = k.mul(x, &iv);
        }
        for i in 0..n {
            if i != col && !k.is_zero(&a[i][col]) {
                let f = a[i][col];
                for j in 0..(n + r) {
                    let t = k.mul(&f, &a[col][j]);
                    a[i][j] = k.sub(&a[i][j], &t);
                }
            }
        }
    }
    Some(a.into_iter().map(|row| row[n..].to_vec()).collect())
}

fn ident(k: &K) -> Mat {
    (0..3).map(|i| (0..3).map(|j| if i == j { k.one() } else { k.zero() }).collect()).collect()
}
fn inv3(k: &K, m: &Mat) -> Option<Mat> {
    solve(k, m, &ident(k))
}
fn matmul(k: &K, a: &Mat, b: &Mat) -> Mat {
    let n = a.len();
    let mm = b[0].len();
    let kk = b.len();
    (0..n)
        .map(|i| {
            (0..mm)
                .map(|j| {
                    let mut s = k.zero();
                    for t in 0..kk {
                        s = k.add(&s, &k.mul(&a[i][t], &b[t][j]));
                    }
                    s
                })
                .collect()
        })
        .collect()
}
fn frob_mat(k: &K, a: &Mat) -> Mat {
    a.iter().map(|r| r.iter().map(|x| k.frob(x)).collect()).collect()
}

// ---------------------------------------------------------------- the construction

pub struct Built {
    pub status: String,
    pub g: Option<[u64; 15]>,
    pub nzero_even: usize,
    pub nsigns: usize,
    pub nstable: usize,
    pub perm_dir: &'static str,
}

fn fail(s: &str) -> Built {
    Built { status: s.to_string(), g: None, nzero_even: 0, nsigns: 0, nstable: 0, perm_dir: "" }
}

pub fn fourth_root(k: &K, d: &E) -> Option<E> {
    let r1 = k.sqrt(d)?;
    let r = k.sqrt(&r1)?;
    let r2 = k.sqr(&r);
    if k.sqr(&r2) == *d {
        Some(r)
    } else {
        None
    }
}

/// Build the F_p quartic X for the kernel `key` of y^2 = f(x), model parameter t, relabelling sig_index.
pub fn build(k: &K, tb: &Tables, sg: &Sig, mo: &Monos, f: &[u64], t: u64, key: &Key, sig_index: usize, rng: &mut Rng) -> Built {
    let p = k.p;
    // roots of f in K, one orbit under Frobenius
    let fk: polyk::Poly<NK> = f.iter().map(|&c| k.c(c as i64)).collect();
    let z = polyk::find_root(k, &fk, rng);
    let mut orbit = vec![z];
    for _ in 0..6 {
        let l = *orbit.last().unwrap();
        orbit.push(k.frob(&l));
    }
    if k.frob(&orbit[6]) != z || !orbit.iter().all(|r| polyk::eval_fp_poly(k, f, r) == k.zero()) {
        return fail("root_orbit_check_failed");
    }
    for i in 0..7 {
        for j in (i + 1)..7 {
            if orbit[i] == orbit[j] {
                return fail("root_orbit_not_distinct");
            }
        }
    }
    let tt = k.c(t as i64);
    let mut us: Vec<E> = vec![];
    for r in &orbit {
        let d = k.sub(r, &tt);
        if k.is_zero(&d) {
            return fail("t_is_a_root_of_f");
        }
        us.push(k.inv(&d));
    }
    us.push(k.zero());
    let sigs = &sg.table[key];
    let sig = sigs[sig_index % sigs.len()];
    let es: Vec<E> = (0..8).map(|i| us[sig[i]]).collect();

    // 8th root of unity z8 (z8^4 = -1) and i4 = z8^2
    let eight = {
        let e = crate::field::big_shr(&k.qm1, 3);
        e
    };
    let minus_one = k.neg(&k.one());
    let z8 = loop {
        let x = k.random(rng);
        if k.is_zero(&x) {
            continue;
        }
        let zc = k.pow_big(&x, &eight);
        let z4 = k.sqr(&k.sqr(&zc));
        if z4 == minus_one {
            break zc;
        }
    };
    let i4 = k.sqr(&z8);

    // theta^2 products
    let mut rho: Vec<E> = vec![];
    for &(i, j) in &tb.pairs {
        let d = k.sub(&es[j], &es[i]);
        let r = match fourth_root(k, &d) {
            Some(r) => r,
            None => return fail("fourth_root_failed"),
        };
        let mut ip = k.one();
        for _ in 0..rng.below(4) {
            ip = k.mul(&ip, &i4);
        }
        rho.push(k.mul(&r, &ip));
    }
    let sq: Vec<E> = rho.iter().map(|r| k.sqr(r)).collect();
    let mut zp = vec![k.one()];
    for _ in 0..7 {
        let l = *zp.last().unwrap();
        zp.push(k.mul(&l, &z8));
    }
    let mut pt: Vec<Option<E>> = vec![None; 512];
    for (key_i, terms) in &tb.prods {
        let mut acc = k.zero();
        for (zk, v) in terms {
            let mut tm = zp[*zk];
            for (idx, &e) in v.iter().enumerate() {
                match e {
                    0 => {}
                    1 => tm = k.mul(&tm, &rho[idx]),
                    2 => tm = k.mul(&tm, &sq[idx]),
                    _ => panic!("unexpected exponent {e}"),
                }
            }
            acc = k.add(&acc, &tm);
        }
        pt[*key_i] = Some(acc);
    }
    let pk = |a: usize, b1: usize, b2: usize| -> E { pt[a * 64 + b1 * 8 + b2].expect("missing product key") };
    let mut theta2 = [k.zero(); 64];
    let mut nzero = 0;
    for &c in &tb.even {
        let (a, b) = ((c >> 3) as usize, (c & 7) as usize);
        theta2[c as usize] = pk(a, b, b);
        if k.is_zero(&theta2[c as usize]) {
            nzero += 1;
        }
    }
    if nzero > 0 {
        let mut b = fail("vanishing_even_theta (hyperelliptic codomain)");
        b.nzero_even = nzero;
        return b;
    }

    // individual theta constants: one square root per row, rest by same-row products
    let mut base = [k.zero(); 64];
    for a in 0..8usize {
        let bs: Vec<usize> = (0..8usize).filter(|&b| q_of(((a << 3) | b) as u8) == 0).collect();
        let b0 = match bs.iter().find(|&&b| !k.is_zero(&pk(a, b, b))) {
            Some(&b) => b,
            None => return fail("zero_row"),
        };
        let t0 = match k.sqrt(&pk(a, b0, b0)) {
            Some(t) => t,
            None => return fail("row_sqrt_failed"),
        };
        let t0i = k.inv(&t0);
        for &b in &bs {
            base[(a << 3) | b] = if b == b0 { t0 } else { k.mul(&pk(a, b0.min(b), b0.max(b)), &t0i) };
        }
        for i in 0..bs.len() {
            for j in i..bs.len() {
                if k.mul(&base[(a << 3) | bs[i]], &base[(a << 3) | bs[j]]) != pk(a, bs[i], bs[j]) {
                    return fail("same_row_product_mismatch");
                }
            }
        }
    }
    // row-sign patterns satisfying every Riemann relation
    struct Rel {
        m: [E; 3],
        mask: [u8; 3],
        s2: i8,
        s3: i8,
    }
    let mut rels: Vec<Rel> = vec![];
    for (ks, s2, s3) in &tb.rels {
        let mut m = [k.zero(); 3];
        let mut mask = [0u8; 3];
        for i in 0..3 {
            let mut v = k.one();
            for &c in &ks[i] {
                v = k.mul(&v, &base[c as usize]);
                let a = (c >> 3) as u8;
                if a >= 1 {
                    mask[i] ^= 1 << a;
                }
            }
            m[i] = v;
        }
        rels.push(Rel { m, mask, s2: *s2, s3: *s3 });
    }
    let mut cands: Vec<u8> = vec![]; // pattern masks (bit a set: row a negated)
    for n in 0..128u32 {
        let mut pm = 0u8;
        for a in 1..=7u32 {
            if (n >> (7 - a)) & 1 == 1 {
                pm |= 1 << a;
            }
        }
        let mut ok = true;
        for r in &rels {
            let sg3: [i8; 3] = [0, 1, 2].map(|i| if (r.mask[i] & pm).count_ones() & 1 == 1 { -1 } else { 1 });
            let t1 = if sg3[0] == 1 { r.m[0] } else { k.neg(&r.m[0]) };
            let mut t2 = if sg3[1] * r.s2 == 1 { r.m[1] } else { k.neg(&r.m[1]) };
            let t3 = if sg3[2] * r.s3 == 1 { r.m[2] } else { k.neg(&r.m[2]) };
            t2 = k.add(&t2, &t3);
            if !k.is_zero(&k.add(&t1, &t2)) {
                ok = false;
                break;
            }
        }
        if ok {
            cands.push(pm);
        }
    }
    if cands.is_empty() {
        let mut b = fail("no_sign_pattern");
        b.nsigns = 0;
        return b;
    }
    let pm = cands[0];
    let mut th = [k.zero(); 64];
    for &c in &tb.even {
        let a = (c >> 3) as u8;
        th[c as usize] = if (pm >> a) & 1 == 1 { k.neg(&base[c as usize]) } else { base[c as usize] };
    }

    // Frobenius action on labels: (Theta^p)(c) = lambda mu4 Theta(g c), g affine
    let s4: Vec<E> = (0..64usize)
        .map(|c| if q_of(c as u8) == 0 { let s = k.frob(&theta2[c]); k.sqr(&k.sqr(&s)) } else { k.zero() })
        .collect();
    // theta2 = Theta (the squares); the lab's Theta[c] ** 4 is the fourth power of the square,
    // so sqr(sqr(.)) is used on both sides.
    let four4: HashMap<E, Vec<u8>> = {
        let mut m: HashMap<E, Vec<u8>> = HashMap::new();
        for &c in &tb.even {
            let t = theta2[c as usize];
            m.entry(k.sqr(&k.sqr(&t))).or_default().push(c);
        }
        m
    };
    let s0inv = k.inv(&s4[0]);
    let mut found: Vec<[u8; 64]> = vec![];
    for &d in &tb.even {
        let t = theta2[d as usize];
        let basef = k.mul(&k.sqr(&k.sqr(&t)), &s0inv);
        let mut g = [0u8; 64];
        let mut ok = true;
        for &c in &tb.even {
            let tt = k.mul(&s4[c as usize], &basef);
            match four4.get(&tt) {
                Some(h) if h.len() == 1 => g[c as usize] = h[0],
                _ => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            let mut seen = [false; 64];
            let mut distinct = 0;
            for &c in &tb.even {
                if !seen[g[c as usize] as usize] {
                    seen[g[c as usize] as usize] = true;
                    distinct += 1;
                }
            }
            if distinct == 36 {
                found.push(g);
            }
        }
    }
    if found.len() != 1 {
        let mut b = fail("frobenius_label_action_failed");
        b.nsigns = cands.len();
        return b;
    }
    let gmap = found[0];
    let h = gmap[0];
    let mut cols = [0u8; 6];
    for kk in 0..6 {
        let e = 1u8 << (5 - kk);
        cols[kk] = gmap[e as usize] ^ h;
    }
    let apply = |c: u8| -> u8 {
        let mut out = h;
        for kk in 0..6 {
            if (c >> (5 - kk)) & 1 == 1 {
                out ^= cols[kk];
            }
        }
        out
    };
    for &c in &tb.even {
        if apply(c) != gmap[c as usize] {
            return fail("label_action_not_affine");
        }
    }
    // g-stable Aronhold set
    let mut stable: Vec<[u8; 7]> = vec![];
    for a in &tb.aronhold {
        let img: Vec<u8> = a.iter().map(|&x| apply(x)).collect();
        if img.iter().all(|x| a.contains(x)) {
            stable.push(*a);
        }
    }
    if stable.is_empty() {
        let mut b = fail("no_frobenius_stable_aronhold_set");
        b.nsigns = cands.len();
        return b;
    }
    let m = stable[0];
    let pi: Vec<usize> = m.iter().map(|&x| m.iter().position(|&y| y == apply(x)).unwrap()).collect();

    // Aronhold matrix by Jacobi's derivative formula
    let dval = |trip: [u8; 3]| -> E {
        let mut srt = trip;
        srt.sort();
        // permutation parity: sort by ODD index == numeric order of codes
        let mut sgn = 1i8;
        for i in 0..3 {
            for j in (i + 1)..3 {
                if trip[i] > trip[j] {
                    sgn = -sgn;
                }
            }
        }
        let key = ((srt[0] as u32) << 12) | ((srt[1] as u32) << 6) | srt[2] as u32;
        let (e5, s) = tb.jac.get(&key).unwrap_or_else(|| panic!("jacobi triple missing"));
        let mut v = k.one();
        for &e in e5 {
            v = k.mul(&v, &th[e as usize]);
        }
        if sgn * s == 1 {
            v
        } else {
            k.neg(&v)
        }
    };
    let mut am: Vec<[E; 3]> = vec![];
    for kk in 4..7usize {
        let n0 = dval([m[kk], m[1], m[2]]);
        let d0 = dval([m[3], m[1], m[2]]);
        let n1 = dval([m[0], m[kk], m[2]]);
        let d1 = dval([m[0], m[3], m[2]]);
        let n2 = dval([m[0], m[1], m[kk]]);
        let d2 = dval([m[0], m[1], m[3]]);
        if k.is_zero(&d0) || k.is_zero(&d1) || k.is_zero(&d2) || k.is_zero(&n0) {
            let mut b = fail("aronhold_degenerate");
            b.nsigns = cands.len();
            b.nstable = stable.len();
            return b;
        }
        let r = [k.mul(&n0, &k.inv(&d0)), k.mul(&n1, &k.inv(&d1)), k.mul(&n2, &k.inv(&d2))];
        let r0i = k.inv(&r[0]);
        am.push([k.mul(&r[0], &r0i), k.mul(&r[1], &r0i), k.mul(&r[2], &r0i)]);
    }

    // Riemann's quartic
    let one = k.one();
    let mone = k.neg(&one);
    let a_inv = |j: usize, i: usize| k.inv(&am[j][i]);
    let mm: Mat = (0..3).map(|i| (0..3).map(|j| a_inv(j, i)).collect()).collect();
    let uu = match solve(k, &mm, &vec![vec![mone]; 3]) {
        Some(u) => u.into_iter().map(|r| r[0]).collect::<Vec<E>>(),
        None => return fail("riemann_singular_1"),
    };
    let at: Mat = (0..3).map(|i| (0..3).map(|j| k.mul(&am[j][i], &uu[j])).collect()).collect();
    let kk_ = match solve(k, &at, &vec![vec![mone]; 3]) {
        Some(u) => u.into_iter().map(|r| r[0]).collect::<Vec<E>>(),
        None => return fail("riemann_singular_2"),
    };
    let mut left: Mat = vec![vec![one; 3]];
    let mut right: Mat = vec![vec![mone; 3]];
    for j in 0..3 {
        left.push((0..3).map(|i| a_inv(j, i)).collect());
        right.push((0..3).map(|i| k.neg(&k.mul(&kk_[j], &am[j][i]))).collect());
    }
    let xi = match solve(k, &left[..3].to_vec(), &right[..3].to_vec()) {
        Some(x) => x,
        None => return fail("riemann_singular_3"),
    };
    for s in 0..3 {
        let mut acc = k.zero();
        for tt_ in 0..3 {
            acc = k.add(&acc, &k.mul(&left[3][tt_], &xi[tt_][s]));
        }
        if acc != right[3][s] {
            let mut b = fail("riemann_linear_system_inconsistent");
            b.nsigns = cands.len();
            b.nstable = stable.len();
            return b;
        }
    }
    let xv: Vec<Hp> = (0..3)
        .map(|s| {
            let mut v = [k.zero(); 3];
            v[s] = one;
            hp_lin(k, mo, &v)
        })
        .collect();
    let xiv: Vec<Hp> = (0..3).map(|r| hp_lin(k, mo, &[xi[r][0], xi[r][1], xi[r][2]])).collect();
    let t0 = hp_mul(k, mo, &xv[0], &xiv[0]);
    let t1 = hp_mul(k, mo, &xv[1], &xiv[1]);
    let t2 = hp_mul(k, mo, &xv[2], &xiv[2]);
    let gp = hp_sub(k, &hp_add(k, &t0, &t1), &t2);
    let t4 = hp_mul(k, mo, &hp_mul(k, mo, &xv[0], &xv[1]), &hp_mul(k, mo, &xiv[0], &xiv[1]));
    let ff = hp_sub(k, &hp_mul(k, mo, &gp, &gp), &hp_scale(k, &t4, &k.c(4)));

    // Frobenius frame check
    let mut lines: Vec<[E; 3]> = vec![[one, k.zero(), k.zero()], [k.zero(), one, k.zero()], [k.zero(), k.zero(), one], [one, one, one]];
    for r in &am {
        lines.push(*r);
    }
    let fs = hp_frob(k, &ff);
    let sa: Vec<[E; 3]> = am.iter().map(|r| [k.frob(&r[0]), k.frob(&r[1]), k.frob(&r[2])]).collect();
    let pinv: Vec<usize> = (0..7).map(|i| pi.iter().position(|&x| x == i).unwrap()).collect();
    let mut hfound: Option<(Mat, &'static str)> = None;
    for (perm, name) in [(&pi, "pi"), (&pinv, "pi^-1")] {
        let ls: Vec<[E; 3]> = (0..7).map(|i| lines[perm[i]]).collect();
        if let Some((hc, ap)) = frame(k, &ls) {
            if ap == sa {
                let hm: [[E; 3]; 3] = [[hc[0][0], hc[0][1], hc[0][2]], [hc[1][0], hc[1][1], hc[1][2]], [hc[2][0], hc[2][1], hc[2][2]]];
                let sub = hp_subst(k, mo, &fs, &hm);
                if hp_proportional(k, &ff, &sub).is_some() {
                    hfound = Some((hc, name));
                    break;
                }
            }
        }
    }
    let (hmat, dir) = match hfound {
        Some(x) => x,
        None => {
            let mut b = fail("frobenius_frame_check_failed");
            b.nsigns = cands.len();
            b.nstable = stable.len();
            return b;
        }
    };
    match descend(k, mo, &ff, &hmat, rng) {
        Ok(g) => Built { status: "ok".into(), g: Some(g), nzero_even: 0, nsigns: cands.len(), nstable: stable.len(), perm_dir: dir },
        Err(e) => {
            let _ = p;
            let mut b = fail(&format!("descent_failed:{e}"));
            b.nsigns = cands.len();
            b.nstable = stable.len();
            b
        }
    }
}

fn frame(k: &K, lines: &[[E; 3]]) -> Option<(Mat, Vec<[E; 3]>)> {
    let first = &lines[..3];
    let first_t: Mat = (0..3).map(|i| (0..3).map(|j| first[j][i]).collect()).collect();
    let rhs: Mat = lines[3].iter().map(|x| vec![*x]).collect();
    let co: Vec<E> = solve(k, &first_t, &rhs)?.into_iter().map(|r| r[0]).collect();
    let h: Mat = (0..3).map(|i| (0..3).map(|j| k.mul(&co[i], &first[i][j])).collect()).collect();
    let hi = inv3(k, &h)?;
    let mut a = vec![];
    for l in &lines[4..] {
        let r: Vec<E> = (0..3)
            .map(|s| {
                let mut acc = k.zero();
                for t in 0..3 {
                    acc = k.add(&acc, &k.mul(&l[t], &hi[t][s]));
                }
                acc
            })
            .collect();
        if k.is_zero(&r[0]) {
            return None;
        }
        let r0 = k.inv(&r[0]);
        a.push([k.mul(&r[0], &r0), k.mul(&r[1], &r0), k.mul(&r[2], &r0)]);
    }
    Some((h, a))
}

/// Hilbert-90 descent: find P with F(P Y) proportional to a form with F_p coefficients.
fn descend(k: &K, mo: &Monos, ff: &Hp, h: &Mat, rng: &mut Rng) -> Result<[u64; 15], String> {
    let n = NK;
    let hinv = inv3(k, h).ok_or("H singular")?;
    let mut hs = vec![ident(k)];
    for _ in 0..n {
        let prev = hs.last().unwrap();
        let nx = matmul(k, &hinv, &frob_mat(k, prev));
        hs.push(nx);
    }
    let nn = &hs[n];
    let c = nn[0][0];
    for i in 0..3 {
        for j in 0..3 {
            if nn[i][j] != (if i == j { c } else { k.zero() }) {
                return Err("norm not scalar".into());
            }
        }
    }
    if k.frob(&c) != c {
        return Err("norm scalar not in F_p".into());
    }
    if c[1..].iter().any(|&x| x != 0) {
        return Err("norm scalar not in F_p (coords)".into());
    }
    let cval = c[0];
    // rescale H -> mu H with Norm(mu) = c
    let mu = loop {
        let mu = k.random(rng);
        if k.is_zero(&mu) {
            continue;
        }
        if k.norm(&mu) == cval {
            break mu;
        }
    };
    let hm: Mat = h.iter().map(|r| r.iter().map(|x| k.mul(&mu, x)).collect()).collect();
    let hminv = inv3(k, &hm).ok_or("Hm singular")?;
    let mut hs2 = vec![ident(k)];
    for _ in 0..(n - 1) {
        let prev = hs2.last().unwrap();
        hs2.push(matmul(k, &hminv, &frob_mat(k, prev)));
    }
    let mut pm: Mat = vec![];
    for _ in 0..20 {
        let rm: Mat = (0..3).map(|_| (0..3).map(|_| k.random(rng)).collect()).collect();
        let mut acc: Mat = (0..3).map(|_| vec![k.zero(); 3]).collect();
        let mut ri = rm.clone();
        for i in 0..n {
            let tm = matmul(k, &hs2[i], &ri);
            for a in 0..3 {
                for b in 0..3 {
                    acc[a][b] = k.add(&acc[a][b], &tm[a][b]);
                }
            }
            ri = frob_mat(k, &ri);
        }
        if inv3(k, &acc).is_some() {
            pm = acc;
            break;
        }
    }
    if pm.is_empty() {
        return Err("no invertible P".into());
    }
    let parr: [[E; 3]; 3] = [[pm[0][0], pm[0][1], pm[0][2]], [pm[1][0], pm[1][1], pm[1][2]], [pm[2][0], pm[2][1], pm[2][2]]];
    let g = hp_subst(k, mo, ff, &parr);
    let k0 = g.c.iter().position(|x| !k.is_zero(x)).ok_or("zero quartic")?;
    let s = k.inv(&g.c[k0]);
    let mut out = [0u64; 15];
    for (i, cf) in g.c.iter().enumerate() {
        let v = k.mul(cf, &s);
        if v[1..].iter().any(|&x| x != 0) {
            return Err("descended coefficient not in F_p".into());
        }
        out[i] = v[0];
    }
    Ok(out)
}
