//! The lifting machinery of slides 16-18, ported from the verified SageMath
//! reference (sage_reference/four_faces.sage):
//!
//!  * [`easy_lift`]            -- the slide-17 2x2 system in (alpha, beta);
//!  * [`lift_weierstrass_indeterminates`] -- "treat the coefficients of the
//!    Weierstrass equation as indeterminates" (5 points, linear algebra);
//!  * [`lift_cubic_10`]        -- "a general cubic form F(X,Y,Z) has 10
//!    coefficients": 9 points, kernel + p-adic deformation scaling;
//!  * [`CubicModel`]           -- conversion of a smooth ternary cubic plus a
//!    rational point to a short Weierstrass model, with the isomorphism
//!    phi : C -> E' sending the chosen point to the origin (both the generic
//!    quartic branch and the degenerate cubic-Delta branch).
//!
//! Monomial order used throughout for ternary cubics:
//!   [X^3, X^2Y, X^2Z, XY^2, XYZ, XZ^2, Y^3, Y^2Z, YZ^2, Z^3]

use crate::ec::{modinv, CurveQ, PtQ};
use crate::linalg::{inv3, kernel_dim1, solve_square, Mat};
use crate::poly::{
    p3_linear, p3_mul, p3_pow, poly_add, poly_compose_linear, poly_mul, poly_scale, poly_sub,
    Poly, Poly3,
};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational as Rat;
use num_traits::{One, Zero};

pub const MONOMS: [(i64, i64, i64); 10] = [
    (3, 0, 0), (2, 1, 0), (2, 0, 1), (1, 2, 0), (1, 1, 1), (1, 0, 2), (0, 3, 0), (0, 2, 1),
    (0, 1, 2), (0, 0, 3),
];

fn rat(i: i64) -> Rat {
    Rat::from(BigInt::from(i))
}

/// True iff  q - c  lies in  p * Z_p  (q rational, c an integer).
pub fn is_deformation(q: &Rat, c: i64, p: i64) -> bool {
    let n = q.numer();
    let d = q.denom();
    let val = n - BigInt::from(c) * d;
    (val % BigInt::from(p)).is_zero()
}

/// The slide-17 easy lift: solve the 2x2 linear system for (alpha, beta)
/// and return  c4 = 23 + p*alpha,  c6 = 11 + p*beta.
pub fn easy_lift(p: i64) -> (Rat, Rat) {
    let rows: Mat = vec![
        vec![rat(p * 7), rat(p)],
        vec![rat(p * 110), rat(p)],
    ];
    // rhs = y^2 - x^3 - 23x - 11 for (7,1) and (110,15)
    let rhs = vec![
        rat(1 - 343 - 23 * 7 - 11),
        rat(225 - 1331000 - 23 * 110 - 11),
    ];
    let sol = solve_square(&rows, &rhs).expect("the 2x2 system is nonsingular");
    let alpha = sol[0].clone();
    let beta = sol[1].clone();
    let c4 = rat(23) + rat(p) * alpha;
    let c6 = rat(11) + rat(p) * beta;
    (c4, c6)
}

/// Lift E/F_p and 5 points given by integer coordinates with the Weierstrass
/// coefficients as indeterminates.  The equations
///
///     y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6
///     <=>  a1*(xy) + a2*(-x^2) + a3*(y) + a4*(-x) + a6*(-1) = x^3 - y^2
///
/// are linear in (a1, a2, a3, a4, a6) over QQ.  The lift is accepted only
/// if it is a p-adic deformation of E.
pub fn lift_weierstrass_indeterminates(
    e_invariants: &[i64; 5],
    pts: &[(i64, i64)],
    p: i64,
) -> Option<CurveQ> {
    assert!(pts.len() == 5);
    let rows: Mat = pts
        .iter()
        .map(|&(x, y)| {
            let x = rat(x);
            let y = rat(y);
            vec![x.clone() * y.clone(), -(x.clone() * x.clone()), y, -x.clone(), rat(-1)]
        })
        .collect();
    let rhs: Vec<Rat> = pts
        .iter()
        .map(|&(x, y)| {
            let x = rat(x);
            let y = rat(y);
            x.clone() * x.clone() * x - y.clone() * y
        })
        .collect();
    let sol = solve_square(&rows, &rhs)?;
    for i in 0..5 {
        if !is_deformation(&sol[i], e_invariants[i], p) {
            return None;
        }
    }
    Some(CurveQ {
        a1: sol[0].clone(),
        a2: sol[1].clone(),
        a3: sol[2].clone(),
        a4: sol[3].clone(),
        a6: sol[4].clone(),
    })
}

/// The slide-18 10-coefficient cubic lift.  Returns the coefficient vector of
/// F (monomial order MONOMS) as integers, congruent to E's cubic form mod p;
/// None if the nullity is not 1 or the cubic is not a deformation of E.
pub fn lift_cubic_10(
    e_invariants: &[i64; 5],
    pts: &[(i64, i64)],
    p: i64,
) -> Option<Vec<BigInt>> {
    assert!(!pts.is_empty() && pts.len() <= 9);
    let a2 = e_invariants[1];
    let a4 = e_invariants[3];
    let a6 = e_invariants[4];
    // E : F_E = X^3 + a2 X^2 Z + a4 X Z^2 + a6 Z^3 - Y^2 Z = 0
    let evec: Vec<i64> = {
        let mut v = vec![0i64; 10];
        v[0] = 1;
        v[2] = a2;
        v[5] = a4;
        v[7] = -1;
        v[9] = a6;
        v
    };

    let rows: Mat = pts
        .iter()
        .map(|&(x, y)| {
            let xv = BigInt::from(x);
            let yv = BigInt::from(y);
            (0..10)
                .map(|i| Rat::from(xv.pow(MONOMS[i].0 as u32) * yv.pow(MONOMS[i].1 as u32)))
                .collect()
        })
        .collect();
    let kern = kernel_dim1(&rows)?;

    // clear denominators: D = lcm of the denominators; v_int = D * v (integral)
    let mut d = BigInt::from(1);
    for v in &kern {
        d = d.lcm(v.denom());
    }
    let mut v_int: Vec<BigInt> = kern
        .iter()
        .map(|v| (v.numer() * &d / v.denom()).clone())
        .collect();

    // make primitive (so its reduction mod p is nonzero)
    let mut g = BigInt::from(0);
    for cj in &v_int {
        g = g.gcd(cj);
    }
    if g.is_zero() {
        return None;
    }
    for cj in v_int.iter_mut() {
        *cj = cj.clone() / &g;
    }

    // reduce mod p; find lambda with vmod = lambda * evec (mod p)
    let vmod: Vec<i64> = v_int.iter().map(|cj| norm_bigint(cj, p)).collect();
    let mut lam: Option<i64> = None;
    for j in 0..10 {
        if evec[j] != 0 && vmod[j] != 0 {
            lam = Some(mul_mod(vmod[j], inv_mod(evec[j], p), p));
            break;
        }
    }
    let lam = lam?;
    if lam == 0 {
        return None;
    }
    for j in 0..10 {
        if vmod[j] != mul_mod(lam, evec[j], p) {
            return None;
        }
    }

    // scale by mu = lam^{-1} (mod p): c = mu * v_int = evec (mod p).
    // The c_j are the actual integers mu*v_int_j (the curve {F=0} over QQ is
    // the kernel cubic itself; the scaling only fixes the mod-p presentation).
    let mu = inv_mod(lam, p);
    let c: Vec<BigInt> = v_int.iter().map(|cj| cj.clone() * BigInt::from(mu)).collect();
    for j in 0..10 {
        assert_eq!(norm_bigint(&c[j], p), norm_bigint(&BigInt::from(evec[j]), p));
    }
    Some(c)
}

fn norm_bigint(v: &BigInt, p: i64) -> i64 {
    let pb = BigInt::from(p);
    let r = ((v % &pb) + &pb) % &pb;
    r.to_string().parse::<i64>().unwrap()
}

fn inv_mod(a: i64, p: i64) -> i64 {
    modinv(a, p)
}

fn mul_mod(a: i64, b: i64, p: i64) -> i64 {
    (((a as i128 * b as i128) % p as i128 + p as i128) % p as i128) as i64
}

// ----------------------------------------------------------------------------
// Cubic -> Weierstrass
// ----------------------------------------------------------------------------

/// The result of [`cubic_to_weierstrass`]: a short Weierstrass model E' and
/// the isomorphism phi : C -> E' (as [`CubicModel::push`]) sending the chosen
/// point P to the origin.
pub struct CubicModel {
    pub eprime: CurveQ,
    m: Mat,
    cc1: Rat,
    cc4: Rat,
    cc7: Rat,
    cc8: Rat,
    branch: Branch,
}

enum Branch {
    /// generic:  w^2 = Delta(s), Delta a quartic with leading coeff cc1^2
    Generic { beta4: Rat, pp: Rat, qq: Rat },
    /// degenerate:  Delta a cubic;  X = A*s + B/3, Y = A*w
    Cubic { a_: Rat, b_: Rat },
}

impl CubicModel {
    /// Push an affine point (x, y, 1) of the original cubic into E'(Q).
    /// Returns Err for points on the tangent at P that are not P (the map is
    /// undefined there in this chart); the origin P maps to O (None).
    pub fn push(&self, q: (Rat, Rat, Rat)) -> Result<Option<PtQ>, String> {
        let qv = [q.0, q.1, q.2];
        let qn: Vec<Rat> = (0..3)
            .map(|i| {
                let mut acc = Rat::zero();
                for j in 0..3 {
                    acc += self.m[i][j].clone() * qv[j].clone();
                }
                acc
            })
            .collect();
        if qn[2].is_zero() {
            if qn[0].is_zero() && !qn[1].is_zero() {
                return Ok(None); // the origin P maps to O
            }
            return Err("point lies on the tangent at P but is not P".to_string());
        }
        let sn = &qn[0] / &qn[2];
        let un = &qn[1] / &qn[2];
        let wn = match &self.branch {
            Branch::Generic { .. } => {
                &self.cc7 * un.clone() * rat(2) + &self.cc1 * sn.clone() * sn.clone()
                    + &self.cc4 * sn.clone() + &self.cc8
            }
            Branch::Cubic { .. } => {
                &self.cc7 * un.clone() * rat(2) + &self.cc4 * sn.clone() + &self.cc8
            }
        };
        match &self.branch {
            Branch::Generic { beta4, pp, qq } => {
                let tn = sn.clone() + beta4;
                let wnp = wn / &self.cc1;
                let un2 = wnp.clone() - tn.clone() * tn.clone();
                let xp = -rat(2) * un2.clone() + pp.clone() / rat(3);
                let yp = rat(2) * tn.clone() * (rat(2) * un2 - pp.clone()) - qq.clone();
                Ok(Some(PtQ { x: xp, y: yp }))
            }
            Branch::Cubic { a_, b_ } => {
                let xp = a_.clone() * sn.clone() + b_.clone() / rat(3);
                let yp = a_.clone() * wn;
                Ok(Some(PtQ { x: xp, y: yp }))
            }
        }
    }
}

/// Convert a smooth ternary cubic (coefficients in MONOMS order) plus a
/// rational point P on it to a short Weierstrass model E' : Y^2 = X^3 + A X + B
/// and the isomorphism phi sending P to O.  Construction (see the Sage
/// reference for details):
///
///  * generic (c1 != 0): pencil of lines through P -> double cover
///    w^2 = Delta(s) (quartic) -> monic/depress -> classical quartic-to-
///    Weierstrass transformation;
///  * degenerate (c1 == 0): Delta is a cubic; complete the cube and rescale
///    X = A*s + B/3, Y = A*w.
pub fn cubic_to_weierstrass(c: &[Rat], p0: (Rat, Rat, Rat)) -> CubicModel {
    assert_eq!(c.len(), 10);
    let (px, py, pz) = p0;

    // tangent at P: gradient of F at P, from the coefficients
    let mut tan = vec![Rat::zero(); 3];
    // monomial value px^i py^j pz^k
    let val = |e: i64, f: i64, g: i64| -> Rat {
        let mut r = Rat::one();
        for _ in 0..e {
            r *= px.clone();
        }
        for _ in 0..f {
            r *= py.clone();
        }
        for _ in 0..g {
            r *= pz.clone();
        }
        r
    };
    for idx in 0..10 {
        let (i, j, k) = MONOMS[idx];
        let coeff = c[idx].clone();
        if coeff.is_zero() {
            continue;
        }
        if i >= 1 {
            tan[0] = tan[0].clone() + coeff.clone() * rat(i) * val(i - 1, j, k);
        }
        if j >= 1 {
            tan[1] = tan[1].clone() + coeff.clone() * rat(j) * val(i, j - 1, k);
        }
        if k >= 1 {
            tan[2] = tan[2].clone() + coeff.clone() * rat(k) * val(i, j, k - 1);
        }
    }
    assert!(!tan.iter().all(Rat::is_zero), "P is a singular point of F");
    // Euler's identity: tan . P = 0
    let euler = &tan[0] * px.clone() + &tan[1] * py.clone() + &tan[2] * pz.clone();
    assert!(euler.is_zero(), "Euler identity failed (P not on F?)");

    // a second line through P (not proportional to the tangent)
    let prop = |a: &[Rat; 3], b: &[Rat; 3]| -> bool {
        a[0].clone() * b[1].clone() == a[1].clone() * b[0].clone()
            && a[1].clone() * b[2].clone() == a[2].clone() * b[1].clone()
    };
    let cands: Vec<Vec<Rat>> = vec![
        vec![py.clone(), -px.clone(), Rat::zero()],
        vec![pz.clone(), Rat::zero(), -px.clone()],
        vec![Rat::zero(), pz.clone(), -py.clone()],
    ];
    let mut l1: Option<Vec<Rat>> = None;
    for cand in &cands {
        if cand.iter().all(Rat::is_zero) {
            continue;
        }
        let cand3 = [cand[0].clone(), cand[1].clone(), cand[2].clone()];
        let tan3 = [tan[0].clone(), tan[1].clone(), tan[2].clone()];
        if !prop(&cand3, &tan3) {
            l1 = Some(cand.clone());
            break;
        }
    }
    let l1 = l1.expect("no second line through P found");
    // a third form not vanishing at P
    let h: Vec<Rat> = if !px.is_zero() {
        vec![Rat::one(), Rat::zero(), Rat::zero()]
    } else if !py.is_zero() {
        vec![Rat::zero(), Rat::one(), Rat::zero()]
    } else {
        vec![Rat::zero(), Rat::zero(), Rat::one()]
    };
    let l2: Vec<Rat> = (0..3)
        .map(|i| l1[i].clone() + tan[i].clone() + h[i].clone())
        .collect();
    let m = vec![l1.clone(), l2.clone(), tan.clone()];
    let minv = inv3(&m).expect("coordinate change is singular");

    // compose F with M^{-1}: new coefficient vector c2 (ternary dict arithmetic)
    let fx = p3_linear(&minv[0][0], &minv[0][1], &minv[0][2]);
    let fy = p3_linear(&minv[1][0], &minv[1][1], &minv[1][2]);
    let fz = p3_linear(&minv[2][0], &minv[2][1], &minv[2][2]);
    let mut acc: Poly3 = std::collections::HashMap::new();
    for idx in 0..10 {
        let (i, j, k) = MONOMS[idx];
        let coeff = c[idx].clone();
        if coeff.is_zero() {
            continue;
        }
        let mut term = p3_pow(&fx, i as u32);
        term = p3_mul(&term, &p3_pow(&fy, j as u32));
        term = p3_mul(&term, &p3_pow(&fz, k as u32));
        for (e, v) in term.iter() {
            *acc.entry(*e).or_insert_with(Rat::zero) += coeff.clone() * v.clone();
        }
    }
    let c2: Vec<Rat> = (0..10)
        .map(|idx| acc.get(&MONOMS[idx]).cloned().unwrap_or_else(Rat::zero))
        .collect();
    assert!(c2[6].is_zero() && c2[3].is_zero(), "coordinate change failed");
    assert!(!c2[7].is_zero(), "P is not a smooth point in the new coordinates");

    let cc0 = c2[0].clone();
    let cc1 = c2[1].clone();
    let cc2 = c2[2].clone();
    let cc4 = c2[4].clone();
    let cc5 = c2[5].clone();
    let cc7 = c2[7].clone();
    let cc8 = c2[8].clone();
    let cc9 = c2[9].clone();

    // Delta(s) = b(s)^2 - 4 c7 g(s), where the fiber over s = Xn/Zn is
    //      c7 Yn^2 + b(s) Yn Zn + g(s) Zn^2 = 0
    // b = cc1 s^2 + cc4 s + cc8 ;  g = cc0 s^3 + cc2 s^2 + cc5 s + cc9
    let zero = Rat::zero();
    let one = Rat::one();
    let b: Poly = vec![cc8.clone(), cc4.clone(), cc1.clone()];
    let g: Poly = vec![cc9.clone(), cc5.clone(), cc2.clone(), cc0.clone()];
    let delta: Poly = {
        let bb = poly_mul(&b, &b);
        let g4 = poly_scale(&g, &(cc7.clone() * rat(4)));
        poly_sub(&bb, &g4)
    };

    if cc1.is_zero() {
        // ---- degenerate branch: Delta has degree 3
        assert_eq!(delta.len(), 4, "c1=0 branch: Delta must be cubic");
        let a_ = delta[3].clone();
        let b_ = delta[2].clone();
        let c_ = delta[1].clone();
        let d_ = delta[0].clone();
        assert!(!a_.is_zero());
        let u0 = b_.clone() / (rat(3) * a_.clone());
        let eps1 = a_.clone() * a_.clone() * c_.clone()
            - a_.clone() * b_.clone() * b_.clone() / rat(3);
        let eps2 = a_.clone() * a_.clone() * d_.clone()
            - b_.clone() * b_.clone() * b_.clone() / rat(27)
            - eps1.clone() * u0;
        let ap = eps1.clone() / a_.clone();
        let bp = eps2;
        let eprime = CurveQ {
            a1: zero.clone(),
            a2: zero.clone(),
            a3: zero.clone(),
            a4: ap.clone(),
            a6: bp.clone(),
        };
        // algebraic verification: A^2 Delta(s) = (A s + B/3)^3 + Ap(A s+B/3) + Bp
        let lhs = poly_scale(&delta, &(a_.clone() * a_.clone()));
        let lin: Poly = vec![b_.clone() / rat(3), a_.clone()];
        let l3 = poly_mul(&lin, &poly_mul(&lin, &lin));
        let l1s = poly_scale(&lin, &ap);
        let rhs = poly_add(&poly_add(&l3, &l1s), &vec![bp.clone()]);
        assert_eq!(lhs.len(), rhs.len(), "c1=0 branch: identity degree mismatch");
        for i in 0..lhs.len() {
            assert!(
                lhs[i] == rhs[i],
                "c1=0 branch: Weierstrass identity fails at degree {}",
                i
            );
        }
        return CubicModel {
            eprime,
            m,
            cc1,
            cc4,
            cc7,
            cc8,
            branch: Branch::Cubic { a_, b_ },
        };
    }

    // ---- generic branch: monic quartic, depressed, classical transformation
    let monic: Poly =
        poly_scale(&delta, &(Rat::one() / (cc1.clone() * cc1.clone())));
    assert_eq!(monic.len(), 5, "generic branch: Delta/cc1^2 must be quartic");
    assert_eq!(monic[4], one);
    let beta = monic[3].clone();
    // depress: monic(t - beta/4) = t^4 + pp t^2 + qq t + rr
    let ddep: Poly =
        poly_compose_linear(&monic, &Rat::one(), &(-beta.clone() / rat(4)));
    assert_eq!(ddep.len(), 5, "depressed quartic must have degree 4");
    assert!(ddep[3].is_zero(), "depression failed");
    let pp = ddep[2].clone();
    let qq = ddep[1].clone();
    let rr = ddep[0].clone();

    let a = -(pp.clone() * pp.clone() / rat(3) + rat(4) * rr.clone());
    let bconst = qq.clone() * qq.clone()
        - rat(8) * pp.clone() * rr.clone() / rat(3)
        + rat(2) * pp.clone() * pp.clone() * pp.clone() / rat(27);
    let eprime = CurveQ {
        a1: zero.clone(),
        a2: zero.clone(),
        a3: zero.clone(),
        a4: a.clone(),
        a6: bconst.clone(),
    };

    // algebraic verification in Q[t][wp]/(wp^2 - Ddep): elements are (a, b)
    // meaning a + b*wp.  Y'^2 = X'^3 + A X' + B must hold identically.
    let qmul = |u: &(Poly, Poly), v: &(Poly, Poly)| -> (Poly, Poly) {
        let (a1, b1) = (u.0.clone(), u.1.clone());
        let (a2, b2) = (v.0.clone(), v.1.clone());
        let newa = poly_add(
            &poly_mul(&a1, &a2),
            &poly_mul(&poly_mul(&b1, &b2), &ddep),
        );
        let newb = poly_add(&poly_mul(&a1, &b2), &poly_mul(&b1, &a2));
        (newa, newb)
    };
    let qadd = |u: &(Poly, Poly), v: &(Poly, Poly)| -> (Poly, Poly) {
        (poly_add(&u.0, &v.0), poly_add(&u.1, &v.1))
    };
    let qneg = |u: &(Poly, Poly)| -> (Poly, Poly) {
        (poly_scale(&u.0, &rat(-1)), poly_scale(&u.1, &rat(-1)))
    };
    let t2: Poly = vec![Rat::zero(), Rat::zero(), Rat::one()];
    // X' = -2u + pp/3 with u = wp - t^2  =>  X' = 2t^2 + pp/3 - 2wp
    let x_q = (
        poly_add(
            &vec![pp.clone() / rat(3), Rat::zero(), Rat::zero()],
            &poly_scale(&t2, &rat(2)),
        ),
        vec![rat(-2)],
    );
    // Y' = 2t(2u - pp) - qq = 4t*wp - 4t^3 - 2pp*t - qq
    let y_q = (
        vec![-qq.clone(), -rat(2) * pp.clone(), Rat::zero(), rat(-4)],
        vec![Rat::zero(), rat(4)],
    );
    let y2 = qmul(&y_q, &y_q);
    let x2 = qmul(&x_q, &x_q);
    let x3 = qmul(&x2, &x_q);
    let ax = qmul(&(vec![a.clone()], vec![Rat::zero()]), &x_q);
    let expr = qneg(&qadd(&x3, &ax));
    let expr = qadd(&y2, &expr);
    let expr = qadd(&expr, &(vec![-bconst.clone()], vec![Rat::zero()]));
    assert!(
        expr.0.iter().all(Rat::is_zero) && expr.1.iter().all(Rat::is_zero),
        "transformation does not satisfy the Weierstrass equation"
    );

    CubicModel {
        eprime,
        m,
        cc1,
        cc4,
        cc7,
        cc8,
        branch: Branch::Generic {
            beta4: beta / rat(4),
            pp,
            qq,
        },
    }
}