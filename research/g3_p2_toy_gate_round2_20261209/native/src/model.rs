//! Increment 4a — the model-builder chain, natively (fpquartic.py port).
//!
//! Given the theta squares (theta.rs) and the individual thetas, rebuild the
//! frozen plane quartic X of the p = 47 instance:
//!
//! 1. **Aronhold sets** (288): 7-subsets of the 28 odd characteristics with
//!    every pairwise sum even (`q(cadd(x,y,m)) == 0`);
//! 2. **stable set**: the unique Aronhold set fixed by the Frobenius label
//!    action g (as a set);
//! 3. **Aronhold matrix** A (3x3): the Jacobi-table determinant ratios
//!    `a_{k1} = D(m_k,m2,m3)/D(m4,m2,m3)` etc. (D via the 2016-entry Jacobi
//!    table: es5 products of individual thetas with the table sign);
//! 4. **Riemann's quartic** F: `(x1 xi1 + x2 xi2 - x3 xi3)^2 - 4 x1 x2 xi1 xi2`
//!    with the frame u1..u4 = X1, X2, X3, X1+X2+X3, u_{5+j} = A[j].X;
//! 5. **frame** H and the perm-direction check (Ap == A^p, F proportional to
//!    F^p(H X));
//! 6. **descent** (Hilbert 90): the cocycle N = H^{-1} sigma(H^{-1})-type
//!    product is scalar c in F_p; rescale H by mu with Norm(mu) = c; then
//!    P = sum_i Hs_i sigma^i(R) and G = F(P Y) has F_p coefficients.
//!
//! Acceptance (test): the descended quartic's point counts over F_{47^k},
//! k = 1..3, equal the frozen (41, 2267, 103469), and #Jac(G)(F_47) = 90523
//! via the increment-1 zeta machinery — the study's own P1 validation
//! criterion. (The study's X was computed in their F_{p^56} tower with their
//! seeded RNG; this crate works in F_{p^28} with deterministic candidates,
//! so equality is up to projective equivalence — the counts + Jacobian order
//! are the agreed acceptance signal.)

use std::collections::{BTreeMap, HashMap};

use crate::ff::Field;
use crate::json::Json;
use crate::tables::{ThetaTables, formulas_dir, load};
use crate::theta::{
    Char, LabelAction, ThetaSquare, even_chars, frobenius_label_action, individual_thetas,
    load_riemann, theta_squares,
};
use crate::tower::{El, Tower};

/// Plane polynomial: exponent triple -> coefficient (little-endian in the
/// three variables).
pub type Poly = BTreeMap<(usize, usize, usize), El>;

/// Exponent of variable s in an exponent triple.
fn exp_at(e: &(usize, usize, usize), s: usize) -> usize {
    match s {
        0 => e.0,
        1 => e.1,
        _ => e.2,
    }
}

/// 3x3 matrix over the tower.
pub type Mat3 = [[El; 3]; 3];

// ---------------------------------------------------------------- characteristics

/// The 28 odd characteristics q(c) = 1, in the study's order.
pub fn odd_chars() -> Vec<Char> {
    let mut out = Vec::new();
    for a in 0..8u64 {
        let av = [(a >> 2) as usize, ((a >> 1) & 1) as usize, (a & 1) as usize];
        for b in 0..8u64 {
            let bv = [(b >> 2) as usize, ((b >> 1) & 1) as usize, (b & 1) as usize];
            let q = (av[0] * bv[0] + av[1] * bv[1] + av[2] * bv[2]) % 2;
            if q == 1 {
                out.push((av, bv));
            }
        }
    }
    out
}

fn cadd(x: &Char, y: &Char) -> Char {
    (
        [(x.0[0] + y.0[0]) % 2, (x.0[1] + y.0[1]) % 2, (x.0[2] + y.0[2]) % 2],
        [(x.1[0] + y.1[0]) % 2, (x.1[1] + y.1[1]) % 2, (x.1[2] + y.1[2]) % 2],
    )
}

fn qchar(c: &Char) -> usize {
    (c.0[0] * c.1[0] + c.0[1] * c.1[1] + c.0[2] * c.1[2]) % 2
}

/// All 288 Aronhold sets: 7-subsets of ODD with every pairwise sum even.
pub fn all_aronhold_sets() -> Vec<[Char; 7]> {
    let odd = odd_chars();
    let mut out = Vec::new();
    let mut cur: Vec<Char> = Vec::new();
    fn bt(cur: &mut Vec<Char>, start: usize, odd: &[Char], out: &mut Vec<[Char; 7]>) {
        if cur.len() == 7 {
            let mut arr = [odd[0]; 7];
            for (i, c) in cur.iter().enumerate() {
                arr[i] = *c;
            }
            out.push(arr);
            return;
        }
        for k in start..odd.len() {
            let m = odd[k];
            // The study's check: all(q(cadd(x, y, m)) == 0 for x, y in
            // combinations(cur, 2)) — every TRIPLE of the final set sums to an
            // even characteristic (the classical Aronhold condition).
            let ok = cur
                .iter()
                .enumerate()
                .all(|(i, x)| cur[i + 1..].iter().all(|y| qchar(&cadd(&cadd(x, y), &m)) == 0));
            if ok {
                cur.push(m);
                bt(cur, k + 1, odd, out);
                cur.pop();
            }
        }
    }
    bt(&mut cur, 0, &odd, &mut out);
    out
}

// ---------------------------------------------------------------- Jacobi table

#[derive(Clone, Debug)]
pub struct JacobiEntry {
    pub es5: Vec<Char>,
    pub sign: i64,
}

/// Typed loader for jacobi.json: keyed by the stored triple (the study keys
/// by the ODD-sorted triple; dval looks up the sorted triple).
pub fn load_jacobi(j: &Json) -> HashMap<(Char, Char, Char), JacobiEntry> {
    let arr = j.as_arr().expect("jacobi array");
    let mut out = HashMap::new();
    for entry in arr {
        let ev = entry.as_arr().expect("entry");
        assert_eq!(ev.len(), 3, "jacobi entry arity");
        let tr = ev[0].as_arr().expect("triple");
        assert_eq!(tr.len(), 3, "triple arity");
        let tc = |x: &Json| {
            let cv = x.as_arr().expect("char");
            let av = cv[0].nums().expect("a bits");
            let bv = cv[1].nums().expect("b bits");
            assert_eq!(av.len(), 3);
            assert_eq!(bv.len(), 3);
            (
                [av[0] as usize, av[1] as usize, av[2] as usize],
                [bv[0] as usize, bv[1] as usize, bv[2] as usize],
            )
        };
        let key = (tc(&tr[0]), tc(&tr[1]), tc(&tr[2]));
        let es5 = ev[1].as_arr().expect("es5").iter().map(tc).collect();
        let sign = ev[2].as_num().expect("sign");
        out.insert(key, JacobiEntry { es5, sign });
    }
    out
}

/// D(trip): the signed es5 product of individual thetas (dval, fpquartic.py:329).
fn dval(
    jac: &HashMap<(Char, Char, Char), JacobiEntry>,
    th: &HashMap<Char, El>,
    trip: [Char; 3],
    t: &Tower,
) -> El {
    let odd = odd_chars();
    let pos = |c: &Char| odd.iter().position(|x| x == c).expect("odd char");
    let mut srt = trip;
    srt.sort_by_key(|c| pos(c));
    let perm: Vec<usize> = srt.iter().map(|c| trip.iter().position(|x| x == c).unwrap()).collect();
    // Sign of the permutation taking trip to srt.
    let mut sg = 1i64;
    for i in 0..3 {
        for j in i + 1..3 {
            if perm[i] > perm[j] {
                sg = -sg;
            }
        }
    }
    let srt_key = (srt[0], srt[1], srt[2]);
    let entry = jac.get(&srt_key).expect("jacobi entry for sorted triple");
    let mut v = t.one();
    for e in &entry.es5 {
        v = t.mul(&v, th.get(e).expect("theta value"));
    }
    if sg * entry.sign == 1 {
        v
    } else {
        t.neg(&v)
    }
}

/// The Aronhold matrix A (3x3) for the stable set m (aronhold_matrix,
/// fpquartic.py:344).
pub fn aronhold_matrix(
    jac: &HashMap<(Char, Char, Char), JacobiEntry>,
    th: &HashMap<Char, El>,
    m: &[Char; 7],
    t: &Tower,
) -> Mat3 {
    let mut A: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn::<El, 3, _>(|_| t.zero()));
    for (ki, &k) in [4usize, 5, 6].iter().enumerate() {
        let d = |a: Char, b: Char, c: Char| dval(jac, th, [a, b, c], t);
        let r = [
            t.mul(&d(m[k], m[1], m[2]), &t.inv(&d(m[3], m[1], m[2]))),
            t.mul(&d(m[0], m[k], m[2]), &t.inv(&d(m[0], m[3], m[2]))),
            t.mul(&d(m[0], m[1], m[k]), &t.inv(&d(m[0], m[1], m[3]))),
        ];
        let r0 = t.inv(&r[0]);
        for s in 0..3 {
            A[ki][s] = t.mul(&r[s], &r0);
        }
    }
    A
}

// ---------------------------------------------------------------- polynomial ops

fn padd(p: &Poly, q: &Poly, t: &Tower, s: i64) -> Poly {
    let mut r = p.clone();
    for (e, c) in q {
        let cc = if s == 1 { c.clone() } else { t.neg(c) };
        let entry = r.entry(*e).or_insert_with(|| t.zero());
        *entry = t.add(entry, &cc);
        if t.is_zero(entry) {
            r.remove(e);
        }
    }
    r
}

fn pmul(p: &Poly, q: &Poly, t: &Tower) -> Poly {
    let mut r: Poly = BTreeMap::new();
    for (e1, c1) in p {
        for (e2, c2) in q {
            let e = (e1.0 + e2.0, e1.1 + e2.1, e1.2 + e2.2);
            let entry = r.entry(e).or_insert_with(|| t.zero());
            *entry = t.add(entry, &t.mul(c1, c2));
            if t.is_zero(entry) {
                r.remove(&e);
            }
        }
    }
    r
}

/// lin(v): the linear form sum v[s] x_s.
fn lin(v: &[El; 3], t: &Tower) -> Poly {
    let mut out = Poly::new();
    for s in 0..3 {
        if !t.is_zero(&v[s]) {
            let mut e = (0, 0, 0);
            match s {
                0 => e.0 = 1,
                1 => e.1 = 1,
                _ => e.2 = 1,
            }
            out.insert(e, v[s].clone());
        }
    }
    out
}

/// subst(F, P): F(P Y), X_s = sum_t P[s][t] Y_t.
pub fn subst(f: &Poly, p: &Mat3, t: &Tower) -> Poly {
    let forms: Vec<Poly> = (0..3).map(|s| lin(&p[s], t)).collect();
    let mut out: Poly = BTreeMap::new();
    for (e, c) in f {
        let mut term: Poly = BTreeMap::new();
        term.insert((0, 0, 0), c.clone());
        for s in 0..3 {
            for _ in 0..exp_at(e, s) {
                term = pmul(&term, &forms[s], t);
            }
        }
        out = padd(&out, &term, t, 1);
    }
    out
}

/// proportional(F, G): G = lam * F for some lam, or None.
fn proportional(f: &Poly, g: &Poly, t: &Tower) -> Option<El> {
    let fk: Vec<_> = f.keys().collect();
    let gk: Vec<_> = g.keys().collect();
    if fk != gk || fk.is_empty() {
        return None;
    }
    let k0 = fk[0];
    let lam = t.mul(&g[k0], &t.inv(&f[k0]));
    for (k, c) in g {
        if c != &t.mul(&lam, &f[k]) {
            return None;
        }
    }
    Some(lam)
}

/// Coefficient-wise Frobenius of a polynomial.
fn frob_poly(f: &Poly, t: &Tower) -> Poly {
    f.iter().map(|(e, c)| (*e, t.pow(c, 47))).collect()
}

// ---------------------------------------------------------------- 3x3 linear algebra

fn ident3(t: &Tower) -> Mat3 {
    let mut m = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        m[i][i] = t.one();
    }
    m
}

fn matmul3(a: &Mat3, b: &Mat3, t: &Tower) -> Mat3 {
    let mut c = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        for j in 0..3 {
            let mut acc = t.zero();
            for k in 0..3 {
                acc = t.add(&acc, &t.mul(&a[i][k], &b[k][j]));
            }
            c[i][j] = acc;
        }
    }
    c
}

/// Solve M X = B (M 3x3, B 3xr): Gaussian elimination; None if singular.
fn solve3(m: &Mat3, b: &[Vec<El>], t: &Tower) -> Option<Vec<Vec<El>>> {
    let n = 3;
    let r = b[0].len();
    let mut aug: Vec<Vec<El>> = (0..n)
        .map(|i| m[i].iter().cloned().chain(b[i].iter().cloned()).collect())
        .collect();
    for col in 0..n {
        let piv = (col..n).find(|&i| !t.is_zero(&aug[i][col]))?;
        aug.swap(col, piv);
        let inv = t.inv(&aug[col][col]);
        for x in aug[col].iter_mut() {
            *x = t.mul(x, &inv);
        }
        for i in 0..n {
            if i != col && !t.is_zero(&aug[i][col]) {
                let f = aug[i][col].clone();
                for k in 0..n + r {
                    aug[i][k] = t.sub(&aug[i][k], &t.mul(&f, &aug[col][k]));
                }
            }
        }
    }
    Some(aug.iter().map(|row| row[n..].to_vec()).collect())
}

fn inv3(m: &Mat3, t: &Tower) -> Option<Mat3> {
    let ident: Vec<Vec<El>> = (0..3)
        .map(|i| (0..3).map(|j| if i == j { t.one() } else { t.zero() }).collect())
        .collect();
    let sol = solve3(m, &ident, t)?;
    let mut out: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = sol[i][j].clone();
        }
    }
    Some(out)
}

fn frob_mat3(m: &Mat3, t: &Tower) -> Mat3 {
    let mut out: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = t.pow(&m[i][j], 47);
        }
    }
    out
}

// ---------------------------------------------------------------- Riemann's quartic

/// Riemann's quartic for the Aronhold frame (riemann_quartic, fpquartic.py:147).
pub fn riemann_quartic(a: &Mat3, t: &Tower) -> (Poly, bool) {
    let one = t.one();
    let mut m: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = t.inv(&a[j][i]);
        }
    }
    let neg1 = t.neg(&one);
    let b: Vec<Vec<El>> = vec![vec![neg1.clone(); 3]; 3];
    let u_sol = solve3(&m, &b, t).expect("M nonsingular");
    let u: [El; 3] = [u_sol[0][0].clone(), u_sol[1][0].clone(), u_sol[2][0].clone()];
    let mut at: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        for j in 0..3 {
            at[i][j] = t.mul(&a[j][i], &u[j]);
        }
    }
    let kk_sol = solve3(&at, &b, t).expect("At nonsingular");
    let kk: [El; 3] = [kk_sol[0][0].clone(), kk_sol[1][0].clone(), kk_sol[2][0].clone()];
    // Left/Right 4x3 systems.
    let mut left: Vec<Vec<El>> = Vec::new();
    left.push(vec![one.clone(), one.clone(), one.clone()]);
    for j in 0..3 {
        left.push(vec![t.inv(&a[j][0]), t.inv(&a[j][1]), t.inv(&a[j][2])]);
    }
    let mut right: Vec<Vec<El>> = Vec::new();
    right.push(vec![neg1.clone(), neg1.clone(), neg1.clone()]);
    for j in 0..3 {
        right.push(vec![
            t.mul(&t.neg(&kk[j]), &a[j][0]),
            t.mul(&t.neg(&kk[j]), &a[j][1]),
            t.mul(&t.neg(&kk[j]), &a[j][2]),
        ]);
    }
    let to_arr = |row: &[El]| -> [El; 3] {
        let mut arr = std::array::from_fn::<El, 3, _>(|_| t.zero());
        for i in 0..3 {
            arr[i] = row[i].clone();
        }
        arr
    };
    let l3: Mat3 = [to_arr(&left[1]), to_arr(&left[2]), to_arr(&left[3])];
    let r3: Vec<Vec<El>> = vec![right[1].clone(), right[2].clone(), right[3].clone()];
    let xi_sol = solve3(&l3, &r3, t).expect("Left nonsingular");
    let ok = (0..3).all(|s| {
        let mut acc = t.zero();
        for tt in 0..3 {
            acc = t.add(&acc, &t.mul(&left[3][tt], &xi_sol[tt][s]));
        }
        acc == right[3][s]
    });
    let x_forms: Vec<Poly> = (0..3)
        .map(|s| {
            let mut v = std::array::from_fn::<El, 3, _>(|_| t.zero());
            v[s] = one.clone();
            lin(&v, t)
        })
        .collect();
    let xi_forms: Vec<Poly> = xi_sol
        .iter()
        .map(|row| {
            let mut arr = std::array::from_fn::<El, 3, _>(|_| t.zero());
            for i in 0..3 {
                arr[i] = row[i].clone();
            }
            lin(&arr, t)
        })
        .collect();
    let gp = padd(
        &padd(&pmul(&x_forms[0], &xi_forms[0], t), &pmul(&x_forms[1], &xi_forms[1], t), t, 1),
        &pmul(&x_forms[2], &xi_forms[2], t),
        t,
        -1,
    );
    let t4 = pmul(&pmul(&pmul(&x_forms[0], &x_forms[1], t), &xi_forms[0], t), &xi_forms[1], t);
    let four = t.from_u64(4);
    let mut four_t4: Poly = BTreeMap::new();
    for (e, c) in &t4 {
        four_t4.insert(*e, t.mul(&four, c));
    }
    let f = padd(&pmul(&gp, &gp, t), &four_t4, t, -1);
    (f, ok)
}

// ---------------------------------------------------------------- frame

/// frame(lines, t): (H, normalized A) from 7 covectors (frame,
/// fpquartic.py:355).
fn frame(lines: &[[El; 3]], t: &Tower) -> Option<(Mat3, Mat3)> {
    let first: Mat3 = [lines[0].clone(), lines[1].clone(), lines[2].clone()];
    let mut first_t: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        for j in 0..3 {
            first_t[i][j] = first[j][i].clone();
        }
    }
    // B = lines[3] as a 3x1 column (Python: [[x] for x in lines[3]]).
    let b: Vec<Vec<El>> = lines[3].iter().map(|x| vec![x.clone()]).collect();
    let co_sol = solve3(&first_t, &b, t)?;
    let co: [El; 3] = [co_sol[0][0].clone(), co_sol[1][0].clone(), co_sol[2][0].clone()];
    let mut h: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        for j in 0..3 {
            h[i][j] = t.mul(&co[i], &first[i][j]);
        }
    }
    let hi = inv3(&h, t)?;
    let mut a_norm: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for (li, l) in lines[4..].iter().enumerate() {
        let mut r = std::array::from_fn::<El, 3, _>(|_| t.zero());
        for s in 0..3 {
            let mut acc = t.zero();
            for tt in 0..3 {
                acc = t.add(&acc, &t.mul(&l[tt], &hi[tt][s]));
            }
            r[s] = acc;
        }
        if t.is_zero(&r[0]) {
            return None;
        }
        let r0 = t.inv(&r[0]);
        for s in 0..3 {
            a_norm[li][s] = t.mul(&r[s], &r0);
        }
    }
    Some((h, a_norm))
}

// ---------------------------------------------------------------- descent

/// descend (fpquartic.py:377): Hilbert-90 descent of F along H in the tower
/// of height n. Returns the F_p quartic, or None.
fn descend(t: &Tower, f: &Poly, h: &Mat3, n: usize) -> Option<BTreeMap<(usize, usize, usize), u64>> {
    let hinv = inv3(h, t)?;
    // Cocycle: Hs[i+1] = Hinv * frob(Hs[i]); N = Hs[n].
    let mut hs: Vec<Mat3> = vec![ident3(t)];
    for _ in 0..n {
        let last = hs.last().unwrap().clone();
        hs.push(matmul3(&hinv, &frob_mat3(&last, t), t));
    }
    let nn = hs[n].clone();
    // N must be scalar c * I with c in F_p.
    let c = nn[0][0].clone();
    for i in 0..3 {
        for j in 0..3 {
            let expect = if i == j { c.clone() } else { t.zero() };
            if nn[i][j] != expect {
                return None;
            }
        }
    }
    if t.pow(&c, 47) != c {
        return None; // c not in F_p
    }
    // Find mu with Norm(mu) = c (deterministic cascade j*var + k).
    let var: El = {
        let mut v = vec![0u64; 28];
        v[1] = 1;
        v
    };
    let mut mu: Option<El> = None;
    'mu: for j in 1..47u64 {
        for k in 0..47u64 {
            let cand = t.add(&t.mul(&t.from_u64(j), &var), &t.from_u64(k));
            // Norm(cand) = prod_{i<n} frob^i(cand).
            let mut fcur = cand.clone();
            let mut nm = t.one();
            for _ in 0..n {
                nm = t.mul(&nm, &fcur);
                fcur = t.pow(&fcur, 47);
            }
            if nm == c {
                mu = Some(cand);
                break 'mu;
            }
        }
    }
    let mu = mu?;
    // Rescale H -> mu H; cocycle Hs over n-1 steps.
    let mut hm: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
    for i in 0..3 {
        for j in 0..3 {
            hm[i][j] = t.mul(&mu, &h[i][j]);
        }
    }
    let hinv2 = inv3(&hm, t)?;
    let mut hs2: Vec<Mat3> = vec![ident3(t)];
    for _ in 0..n.saturating_sub(1) {
        let last = hs2.last().unwrap().clone();
        hs2.push(matmul3(&hinv2, &frob_mat3(&last, t), t));
    }
    // Deterministic R candidates until Pm = sum_i Hs2[i] frob^i(R) is invertible.
    let r_candidates: Vec<Mat3> = {
        let mut out = Vec::new();
        for (d1, d2, d3) in [(1u64, 2u64, 3u64), (2, 3, 1), (3, 1, 2), (1, 2, 5), (5, 3, 2), (2, 5, 3)] {
            let mut m = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
            m[0][0] = t.from_u64(d1);
            m[1][1] = t.from_u64(d2);
            m[2][2] = t.from_u64(d3);
            out.push(m);
        }
        out
    };
    let mut pm: Option<Mat3> = None;
    for rm in &r_candidates {
        let mut rcur = rm.clone();
        let mut pmc: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
        for i in 0..n {
            let tt = matmul3(&hs2[i], &rcur, t);
            for a in 0..3 {
                for b in 0..3 {
                    pmc[a][b] = t.add(&pmc[a][b], &tt[a][b]);
                }
            }
            rcur = frob_mat3(&rcur, t);
        }
        if inv3(&pmc, t).is_some() {
            pm = Some(pmc);
            break;
        }
    }
    let pm = pm?;
    // G = F(P Y), normalized, with F_p coefficients.
    let mut g = subst(f, &pm, t);
    if g.is_empty() {
        return None;
    }
    let k0 = *g.keys().next().unwrap();
    let s = t.inv(&g[&k0]);
    for c in g.values_mut() {
        *c = t.mul(c, &s);
    }
    let mut out: BTreeMap<(usize, usize, usize), u64> = BTreeMap::new();
    for (e, c) in &g {
        // Coefficient in F_p: c^p = c and all tower coefficients above 0 vanish.
        if t.pow(c, 47) != *c {
            return None;
        }
        if c.iter().skip(1).any(|&x| x != 0) {
            return None;
        }
        out.insert(*e, c[0]);
    }
    Some(out)
}

// ---------------------------------------------------------------- the full chain

/// What build_x produces: the descended quartic over F_p plus diagnostics.
#[derive(Clone, Debug)]
pub struct BuiltX {
    /// The quartic G over F_47: exponent triple -> coefficient.
    pub g: BTreeMap<(usize, usize, usize), u64>,
    /// Which perm direction matched ("pi" or "pi^-1").
    pub direction: String,
    /// The Riemann linear-system consistency flag.
    pub riemann_ok: bool,
}

/// Run the full model-builder chain for the frozen instance.
pub fn build_x(t: &Tower, tables: &ThetaTables) -> Option<BuiltX> {
    // es values (t = 4, the census row's parameter).
    let es = crate::roots::es_values(t, 4);
    // Theta squares.
    let sq = theta_squares(t, tables, &es);
    // Individual thetas: the first candidate (the study's cands[0]).
    let rels = load_riemann(&tables.riemann_raw);
    let cands = individual_thetas(t, &sq, &rels);
    assert!(!cands.is_empty(), "no individual-theta candidates");
    let chars = even_chars();
    let mut th: HashMap<Char, El> = HashMap::new();
    for (i, c) in chars.iter().enumerate() {
        th.insert(*c, cands[0].vals[i].clone());
    }
    // Label action.
    let act: LabelAction = frobenius_label_action(t, &sq).expect("label action");
    // Stable Aronhold set.
    let aron = all_aronhold_sets();
    assert_eq!(aron.len(), 288, "288 Aronhold sets");
    let stable: Vec<[Char; 7]> = aron
        .into_iter()
        .filter(|m| {
            let img: std::collections::BTreeSet<Char> = m.iter().map(|c| act.apply(c)).collect();
            let orig: std::collections::BTreeSet<Char> = m.iter().copied().collect();
            img == orig
        })
        .collect();
    assert_eq!(stable.len(), 1, "exactly one stable Aronhold set, got {}", stable.len());
    let m = stable[0];
    // pi = the permutation on m induced by g.
    let pi: Vec<usize> = m
        .iter()
        .map(|x| {
            let gx = act.apply(x);
            m.iter().position(|y| *y == gx).expect("g maps m to m")
        })
        .collect();
    // Aronhold matrix + Riemann quartic.
    let jac = load_jacobi(&tables.jacobi_raw);
    let a = aronhold_matrix(&jac, &th, &m, t);
    let (f, riemann_ok) = riemann_quartic(&a, t);
    assert!(riemann_ok, "Riemann linear system inconsistent");
    // lines = [e0, e1, e2, (1,1,1)] + rows of A.
    let one = t.one();
    let zero = t.zero();
    let mut lines: Vec<[El; 3]> = Vec::new();
    lines.push([one.clone(), zero.clone(), zero.clone()]);
    lines.push([zero.clone(), one.clone(), zero.clone()]);
    lines.push([zero.clone(), zero.clone(), one.clone()]);
    lines.push([one.clone(), one.clone(), one.clone()]);
    for r in &a {
        lines.push(r.clone());
    }
    let f_p = frob_poly(&f, t);
    let pi_inv: Vec<usize> = {
        let mut v = vec![0; 7];
        for (i, &p) in pi.iter().enumerate() {
            v[p] = i;
        }
        v
    };
    let mut h: Option<Mat3> = None;
    let mut direction = String::new();
    for (di, perm) in [pi.clone(), pi_inv].iter().enumerate() {
        let permuted: Vec<[El; 3]> = perm.iter().map(|&i| lines[i].clone()).collect();
        let (hc, ap) = match frame(&permuted, t) {
            Some(x) => x,
            None => continue,
        };
        // sA = A^p.
        let mut sa: Mat3 = std::array::from_fn::<[El; 3], 3, _>(|_| std::array::from_fn(|_| t.zero()));
        for i in 0..3 {
            for j in 0..3 {
                sa[i][j] = t.pow(&a[i][j], 47);
            }
        }
        if ap != sa {
            continue;
        }
        if proportional(&f, &subst(&f_p, &hc, t), t).is_some() {
            h = Some(hc);
            direction = if di == 0 { "pi".to_string() } else { "pi^-1".to_string() };
            break;
        }
    }
    let h = h?;
    // Descent in the F_{p^28} tower (n = 28).
    let g = descend(t, &f, &h, 28)?;
    Some(BuiltX { g, direction, riemann_ok })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::count::{count_quartic_fibre, QuarticTerms};
    use crate::ff::{PrimeField, SmallExt};
    use crate::instance::{x_terms, EXPECTED_COUNTS, EXPECTED_J_ORDER};
    use crate::zeta::zeta_from_counts;
    use std::sync::OnceLock;

    fn tower() -> &'static Tower {
        static T: OnceLock<Tower> = OnceLock::new();
        T.get_or_init(Tower::new)
    }

    fn tables() -> &'static ThetaTables {
        static TB: OnceLock<ThetaTables> = OnceLock::new();
        TB.get_or_init(|| load(&formulas_dir()).expect("load tables"))
    }

    #[test]
    fn aronhold_sets_count() {
        assert_eq!(all_aronhold_sets().len(), 288);
    }

    #[test]
    fn jacobi_table_loads() {
        let j = load_jacobi(&tables().jacobi_raw);
        assert_eq!(j.len(), 2016);
    }

    #[test]
    fn built_x_matches_frozen_counts_and_jacobian_order() {
        let t = tower();
        let built = build_x(t, tables()).expect("build_x failed");
        assert!(built.riemann_ok);
        // Convert to QuarticTerms and count points over F_{47^k}.
        let terms: QuarticTerms = built
            .g
            .iter()
            .map(|(e, c)| ((e.0 as u64, e.1 as u64, e.2 as u64), *c))
            .collect();
        // Sanity: the quartic has the expected shape (degree-4, nonzero).
        assert!(!terms.is_empty());
        let pf = PrimeField::new(47);
        let mut counts = [0u64; 3];
        for k in 1..=3 {
            let fld = SmallExt::new(&pf, k);
            counts[k - 1] = count_quartic_fibre(&fld, &terms);
        }
        assert_eq!(
            counts, EXPECTED_COUNTS,
            "descended quartic counts {:?} != frozen {:?}",
            counts, EXPECTED_COUNTS
        );
        let z = zeta_from_counts(47, [counts[0] as i128, counts[1] as i128, counts[2] as i128]);
        assert_eq!(z.order, EXPECTED_J_ORDER, "descended #Jac != 90523");
    }
}
