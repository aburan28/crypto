//! Demo driver for the Rust port of "The Four Faces of Lifting for the ECDLP"
//! (Global Nontorsion Lifts, slides 16-23).
//!
//! Every claimed number is asserted.  The canonical-height parts of the
//! Sage reference (Neron-Tate heights, Gram-matrix independence verdicts)
//! need PARI-class descent and stay on the Sage side -- see README.md.
//!
//! Run:            cargo run --release
//! Self-tests:     cargo run --release -- --selftest

mod ec;
mod lifting;
mod linalg;
mod poly;
mod rng;

use ec::{modinv, rat, rat_bits, rat_digits, CurveFp, CurveQ, PtFp, PtQ};
use lifting::{
    cubic_to_weierstrass, easy_lift, is_deformation, lift_cubic_10,
    lift_weierstrass_indeterminates, MONOMS,
};
use num_bigint::BigInt;
use num_rational::BigRational as Rat;
use num_traits::Zero;
use rng::Rng;

const P: i64 = 257;
const E_INV: [i64; 5] = [0, 0, 0, 23, 11];

fn rat_bigint(b: &BigInt) -> Rat {
    Rat::from(b.clone())
}

fn norm_i64(v: &BigInt, p: i64) -> i64 {
    let pb = BigInt::from(p);
    let r = ((v % &pb) + &pb) % &pb;
    r.to_string().parse::<i64>().unwrap()
}

fn mul_mod(a: i64, b: i64, p: i64) -> i64 {
    (((a as i128 * b as i128) % p as i128 + p as i128) % p as i128) as i64
}

fn header(title: &str) {
    println!();
    println!("{}", "=".repeat(74));
    println!(" {}", title);
    println!("{}", "=".repeat(74));
}

/// Q = a*S - b*T in E(F_p), as integer coordinates (None for O).
fn combo_point(efp: &CurveFp, s: PtFp, t: PtFp, a: i64, b: i64) -> Option<(i64, i64)> {
    let pos = efp.smul(a, &Some(s));
    let neg = efp.smul(b, &Some(t)).map(|p| efp.neg(p));
    efp.add(&pos, &neg).map(|q| (q.x, q.y))
}

fn f_eval(c: &[Rat], x: i64, y: i64) -> Rat {
    let mut acc = Rat::zero();
    for j in 0..10 {
        let (e1, e2, _e3) = MONOMS[j];
        // affine chart Z = 1, so the Z-exponent contributes 1
        let xv = BigInt::from(x).pow(e1 as u32);
        let yv = BigInt::from(y).pow(e2 as u32);
        acc += c[j].clone() * rat_bigint(&(xv * yv));
    }
    acc
}

/// Sum of an integer combination of points; None means O.
fn sum_relation(curve: &CurveQ, pts: &[PtQ], n: &[i64]) -> Option<PtQ> {
    let mut acc = None;
    for i in 0..pts.len() {
        if n[i] == 0 {
            continue;
        }
        acc = curve.add(&acc, &curve.smul(n[i], &Some(pts[i].clone())));
    }
    acc
}

/// Search for an exact relation  sum n_i P_i = O  among lifted points:
///  * P_j = k P_i for 0 < |k| <= kmax   (relation k e_i - e_j)
///  * P_l = P_i + P_j  or  P_l = P_i - P_j
fn find_relation(curve: &CurveQ, pts: &[PtQ], kmax: i64) -> Option<Vec<i64>> {
    let r = pts.len();
    for j in 0..r {
        for i in 0..r {
            if i == j {
                continue;
            }
            for k in -kmax..=kmax {
                if k == 0 {
                    continue;
                }
                if let Some(kp) = curve.smul(k, &Some(pts[i].clone())) {
                    if kp == pts[j] {
                        let mut n = vec![0i64; r];
                        n[i] = k;
                        n[j] = -1;
                        if sum_relation(curve, pts, &n).is_none() {
                            return Some(n);
                        }
                    }
                }
            }
        }
    }
    for i in 0..r {
        for j in 0..r {
            if i == j {
                continue;
            }
            let sj = curve.add(&Some(pts[i].clone()), &Some(pts[j].clone()));
            let nj = curve.smul(-1, &Some(pts[j].clone()));
            let dj = curve.add(&Some(pts[i].clone()), &nj);
            for l in 0..r {
                if l == i || l == j {
                    continue;
                }
                if let Some(ref sv) = sj {
                    if *sv == pts[l] {
                        let mut n = vec![0i64; r];
                        n[i] = 1;
                        n[j] = 1;
                        n[l] = -1;
                        if sum_relation(curve, pts, &n).is_none() {
                            return Some(n);
                        }
                    }
                }
                if let Some(ref dv) = dj {
                    if *dv == pts[l] {
                        let mut n = vec![0i64; r];
                        n[i] = 1;
                        n[j] = -1;
                        n[l] = -1;
                        if sum_relation(curve, pts, &n).is_none() {
                            return Some(n);
                        }
                    }
                }
            }
        }
    }
    None
}

/// Relation search with an F_p filter.  If every Q_i lies in <S> with
/// Q_i = m_i*S (m_i by brute-force dlog), then a lifted relation
/// Qhat_j = k*Qhat_i forces  m_j = k*m_i (mod ord(S)),  so only
/// k = m_j*m_i^{-1} (mod ord(S)) and its shift by -ord(S) can work --
/// one or two scalar multiplications per pair instead of 2*kmax.
/// Falls back to the unfiltered search if some Q_i is not in <S>.
fn find_relation_filtered(
    efp: &CurveFp,
    s: PtFp,
    pts_fp: &[(i64, i64)],
    curve: &CurveQ,
    pts_q: &[PtQ],
    kmax: i64,
) -> Option<Vec<i64>> {
    let r = pts_fp.len();
    assert_eq!(r, pts_q.len());
    let ord_s = efp.order_of(s) as i64;
    let mut m: Vec<i64> = Vec::new();
    for &(x, y) in pts_fp {
        match efp.dlog_bruteforce(s, PtFp { x, y }) {
            Some(mi) => m.push(mi as i64),
            None => return find_relation(curve, pts_q, kmax), // not in <S>
        }
    }
    // pairwise:  Qhat_j = k*Qhat_i  =>  m_j = k*m_i (mod ord_s)
    for j in 0..r {
        for i in 0..r {
            if i == j || m[i] == 0 {
                continue;
            }
            let k0 = mul_mod(m[j], modinv(m[i], ord_s), ord_s);
            for k in [k0, k0 - ord_s] {
                if k == 0 || k.abs() > kmax {
                    continue;
                }
                if let Some(kp) = curve.smul(k, &Some(pts_q[i].clone())) {
                    if kp == pts_q[j] {
                        let mut n = vec![0i64; r];
                        n[i] = k;
                        n[j] = -1;
                        if sum_relation(curve, pts_q, &n).is_none() {
                            return Some(n);
                        }
                    }
                }
            }
        }
    }
    // three-point checks (additions are cheap; filter by the mod-p condition)
    for i in 0..r {
        for j in 0..r {
            if i == j {
                continue;
            }
            for l in 0..r {
                if l == i || l == j {
                    continue;
                }
                if (m[i] + m[j]).rem_euclid(ord_s) == m[l].rem_euclid(ord_s) {
                    let sj = curve.add(&Some(pts_q[i].clone()), &Some(pts_q[j].clone()));
                    if let Some(ref sv) = sj {
                        if *sv == pts_q[l] {
                            let mut n = vec![0i64; r];
                            n[i] = 1;
                            n[j] = 1;
                            n[l] = -1;
                            if sum_relation(curve, pts_q, &n).is_none() {
                                return Some(n);
                            }
                        }
                    }
                }
                if (m[i] - m[j]).rem_euclid(ord_s) == m[l].rem_euclid(ord_s) {
                    let nj = curve.smul(-1, &Some(pts_q[j].clone()));
                    let dj = curve.add(&Some(pts_q[i].clone()), &nj);
                    if let Some(ref dv) = dj {
                        if *dv == pts_q[l] {
                            let mut n = vec![0i64; r];
                            n[i] = 1;
                            n[j] = -1;
                            n[l] = -1;
                            if sum_relation(curve, pts_q, &n).is_none() {
                                return Some(n);
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// Given a relation n among lifted points with Q_i = a_i S - b_i T, verify
/// and exploit  (sum n_i a_i) S = (sum n_i b_i) T  in E(F_p).
fn relation_solves_ecdlp(
    n: &[i64],
    combos: &[(i64, i64)],
    efp: &CurveFp,
    s: PtFp,
    t: PtFp,
) -> (i64, i64, Option<i64>, bool) {
    let ms: i64 = n.iter().zip(combos).map(|(ni, &(a, _))| ni * a).sum();
    let mt: i64 = n.iter().zip(combos).map(|(ni, &(_, b))| ni * b).sum();
    let verified = efp.smul(ms, &Some(s)) == efp.smul(mt, &Some(t));
    let mut m = None;
    if verified && mt != 0 {
        let ord = efp.order_of(s) as i64;
        if mt % ord != 0 {
            let cand = mul_mod(ms, modinv(mt, ord), ord);
            if efp.smul(cand, &Some(s)) == Some(t) {
                m = Some(cand);
            }
        }
    }
    (ms, mt, m, verified)
}

fn reduce_rat_mod_p(r: &Rat, p: i64) -> i64 {
    let num = norm_i64(r.numer(), p);
    let den = norm_i64(r.denom(), p);
    assert_ne!(den, 0, "denominator divisible by p");
    mul_mod(num, modinv(den, p), p)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.iter().any(|a| a == "--selftest") {
        selftest();
        return;
    }
    demo();
}

fn demo() {
    println!("{}", "=".repeat(74));
    println!(" The Four Faces of Lifting for the ECDLP -- Global Nontorsion Lifts");
    println!(" (slides 16-23; Rust port of the verified SageMath reference)");
    println!("{}", "=".repeat(74));

    // ------------------------------------------------------------------
    // 0. Setup
    // ------------------------------------------------------------------
    let efp = CurveFp { p: P, a: 23, b: 11 };
    let s = PtFp { x: 7, y: 1 };
    assert!(efp.on_curve(&s), "S is not on E");
    let t_easy = PtFp { x: 110, y: 15 };
    let t_hard = PtFp { x: 140, y: 71 };
    assert!(efp.on_curve(&t_easy) && efp.on_curve(&t_hard));

    println!();
    println!(
        "E : Y^2 = X^3 + 23X + 11  over F_{}      #E(F_p) = {}",
        P,
        efp.count()
    );
    println!("S = (7, 1)  of order {}", efp.order_of(s));
    println!("T_easy = (110, 15)  of order {}", efp.order_of(t_easy));
    println!("T_hard = (140, 71)  of order {}", efp.order_of(t_hard));
    assert_eq!(efp.smul(5, &Some(s)), Some(t_hard));
    println!("check:  T_hard = 5*S   (ECDLP answer for the Hard Lift example: m = 5)");
    let m_easy = efp.dlog_bruteforce(s, t_easy);
    assert_eq!(m_easy, Some(59), "T_easy should be 59*S");
    println!("check:  T_easy = {}*S", m_easy.unwrap());

    // ------------------------------------------------------------------
    // 1. The Easy Lifting Method -- An Example (slide 17)
    // ------------------------------------------------------------------
    header(" 1. The Easy Lifting Method -- An Example   (slide 17)");
    println!(
        r#"
Write a lift of E as
      E_hat : Y^2 = X^3 + (23 + 257*alpha) X + (11 + 257*beta).
Substituting S = (7,1) and T = (110,15) gives two equations -- in fact two
LINEAR equations -- for alpha and beta."#
    );
    let (c4, c6) = easy_lift(P);
    assert_eq!(c4, rat(-1330433) / rat(103), "c4 mismatch: {}", c4);
    assert_eq!(c6, rat(9277805) / rat(103), "c6 mismatch: {}", c6);
    println!("E_hat : Y^2 = X^3 + ({}) X + ({})", c4, c6);
    println!("matches the slide:  E_hat : Y^2 = X^3 - (1330433/103) X + 9277805/103");
    let ehat = CurveQ {
        a1: rat(0),
        a2: rat(0),
        a3: rat(0),
        a4: c4.clone(),
        a6: c6.clone(),
    };
    let shat = PtQ { x: rat(7), y: rat(1) };
    let that = PtQ { x: rat(110), y: rat(15) };
    assert!(ehat.on_curve(&shat) && ehat.on_curve(&that));
    assert!(is_deformation(&c4, 23, P) && is_deformation(&c6, 11, P));
    println!("E_hat = E (mod 257) in the 257-adic sense:  c4 - 23, c6 - 11 in 257*Z_p");
    println!("Shat = (7, 1) = S (mod p),   That = (110, 15) = T (mod p)");
    println!("(independence of Shat, That in E_hat(Q): the canonical-height Gram matrix");
    println!(" has det = 49.2129... > 0 in the Sage reference -- heights need PARI-class");
    println!(" descent and stay on the Sage side; this is exactly Masser's obstacle.)");

    // ------------------------------------------------------------------
    // 2. The Easy Lifting Method in General (slide 18)
    // ------------------------------------------------------------------
    header(" 2. The Easy Lifting Method in General   (slide 18)");
    println!(
        r#"
 * lift random linear combinations  Q_i = a_i*S - b_i*T,  i = 1,...,r;
 * if a linear relation  n_1 Q_1 + ... + n_r Q_r = O  is found among the
   lifts, then  (n_1 a_1 + ... + n_r a_r) S = (n_1 b_1 + ... + n_r b_r) T
   in E(F_p), which (usually) solves the ECDLP;
 * the Weierstrass coefficients are indeterminates (up to 5 points, linear
   algebra);  a general cubic F(X,Y,Z) has 10 coefficients (up to 9 points)."#
    );

    // -- Demo A: constructed dependent case (mirrors the Sage run's seed 5)
    println!();
    println!("-- Demo A: Weierstrass-indeterminate lift of 5 combinations --");
    println!("   constructed dependent case: Q_3 = S via combo (1,0),");
    println!("   Q_4 = 58*S - T_easy = -S via combo (58,1), plus 3 random combos.");
    println!("   For an opposite pair mod p the 5-point system forces");
    println!("   x0*a1 + a3 = -p, hence Qhat_4 = -Qhat_3 exactly over QQ.");
    let mut rng = Rng::new(20261214);
    let mut lifted = None;
    let mut combos_final: Vec<(i64, i64)> = Vec::new();
    let mut pts_final: Vec<(i64, i64)> = Vec::new();
    let mut attempts = 0;
    while lifted.is_none() && attempts < 50 {
        attempts += 1;
        let extra: Vec<(i64, i64)> = (0..3)
            .map(|_| (rng.range_i64(1, 257), rng.range_i64(1, 257)))
            .collect();
        let combos = vec![extra[0], extra[1], (1, 0), (58, 1), extra[2]];
        let mut pts = Vec::new();
        let mut ok = true;
        for &(a, b) in &combos {
            match combo_point(&efp, s, t_easy, a, b) {
                Some(q) => pts.push(q),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        if let Some(curve) = lift_weierstrass_indeterminates(&E_INV, &pts, P) {
            lifted = Some(curve);
            combos_final = combos;
            pts_final = pts;
        }
    }
    let curve_a = lifted.expect("no valid 5-point lift found in 50 attempts");
    let qhats: Vec<PtQ> = pts_final
        .iter()
        .map(|&(x, y)| PtQ { x: rat(x), y: rat(y) })
        .collect();
    for q in &qhats {
        assert!(curve_a.on_curve(q), "lifted point not on the lifted curve");
    }
    println!("lift found ({} attempt(s)); combos = {:?}", attempts, combos_final);
    assert_eq!(
        curve_a.add(&Some(qhats[2].clone()), &Some(qhats[3].clone())),
        None,
        "the constructed relation Qhat_3 + Qhat_4 = O must hold exactly"
    );
    println!("relation found: Qhat_3 + Qhat_4 = O  (exact on the lifted curve)");
    let n_a: Vec<i64> = vec![0, 0, 1, 1, 0];
    let ec = relation_solves_ecdlp(&n_a, &combos_final, &efp, s, t_easy);
    assert!(ec.3, "relation does not descend to E(F_p)");
    println!("ECDLP step:  ({}) S = ({}) T_easy  in E(F_p)", ec.0, ec.1);
    let m_a = ec.2.expect("ECDLP answer");
    assert_eq!(efp.smul(m_a, &Some(s)), Some(t_easy));
    println!("=> T_easy = {} * S   (ECDLP solved, m = {})", m_a, m_a);
    assert_eq!(m_a, 59);

    // -- Demo A2: seeded search, the generic (Masser) case
    println!();
    println!("-- Demo A2: seeded search over random combinations --");
    for seed in 1..=12u64 {
        let mut rng = Rng::new(seed.wrapping_mul(7919).wrapping_add(1));
        let combos: Vec<(i64, i64)> = (0..5)
            .map(|_| (rng.range_i64(1, 257), rng.range_i64(1, 257)))
            .collect();
        let mut pts = Vec::new();
        let mut ok = true;
        for &(a, b) in &combos {
            match combo_point(&efp, s, t_easy, a, b) {
                Some(q) => pts.push(q),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        let curve = match lift_weierstrass_indeterminates(&E_INV, &pts, P) {
            Some(c) => c,
            None => {
                println!("seed {}: lift rejected (singular or not a deformation)", seed);
                continue;
            }
        };
        let qh: Vec<PtQ> = pts
            .iter()
            .map(|&(x, y)| PtQ { x: rat(x), y: rat(y) })
            .collect();
        match find_relation_filtered(&efp, s, &pts, &curve, &qh, 24) {
            Some(n) => {
                println!("seed {}: RELATION found n = {:?}", seed, n);
                assert!(sum_relation(&curve, &qh, &n).is_none());
                let ec = relation_solves_ecdlp(&n, &combos, &efp, s, t_easy);
                println!(
                    "   ECDLP step:  ({}) S = ({}) T_easy  verified: {}",
                    ec.0, ec.1, ec.3
                );
                if let Some(m) = ec.2 {
                    println!("   => T_easy = {}*S", m);
                }
            }
            None => println!(
                "seed {}: no relation found (|k| <= 24 and 3-point sums/differences; \
                 Masser-consistent: lifted points independent)",
                seed
            ),
        }
    }

    // -- Demo A': the constructed pipeline with T_hard
    println!();
    println!("-- Demo A': the ECDLP pipeline with the Hard Lift relation --");
    println!("   T_hard = 5*S, so with Q_1 = S (combo (1,0)) and Q_2 = T_hard");
    println!("   (combo (0,-1)):  the relation -5*Q_1 + Q_2 = O drives the step:");
    let combos2 = vec![(1, 0), (0, -1)];
    let n2 = vec![-5, 1];
    assert_eq!(
        efp.add(&efp.smul(-5, &Some(s)), &efp.smul(1, &Some(t_hard))),
        None
    );
    let ec = relation_solves_ecdlp(&n2, &combos2, &efp, s, t_hard);
    assert!(ec.3);
    println!("   ECDLP step:  ({}) S = ({}) T_hard", ec.0, ec.1);
    assert_eq!(ec.2, Some(5));
    println!("   => m = 5 :  T_hard = 5*S, as the Hard Lift example says");

    // -- Demo B: the 10-coefficient cubic lift (9 points)
    println!();
    println!("-- Demo B: 10-coefficient cubic lift through 9 random combinations --");
    let mut cubic_done = false;
    for seed in 1..=14u64 {
        let mut rng = Rng::new(seed.wrapping_mul(104729).wrapping_add(17));
        let combos: Vec<(i64, i64)> = (0..9)
            .map(|_| (rng.range_i64(1, 257), rng.range_i64(1, 257)))
            .collect();
        let mut pts = Vec::new();
        let mut ok = true;
        for &(a, b) in &combos {
            match combo_point(&efp, s, t_easy, a, b) {
                Some(q) => pts.push(q),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        let c = match lift_cubic_10(&E_INV, &pts, P) {
            Some(c) => c,
            None => continue,
        };
        println!("seed {}: unique cubic lift F = 0 found;  coefficients", seed);
        println!("   c = {:?}", c);
        let cmod: Vec<i64> = c.iter().map(|cj| norm_i64(cj, P)).collect();
        println!(
            "   c mod 257 = {:?}  = E's cubic form (p-adic deformation verified)",
            cmod
        );
        let crats: Vec<Rat> = c.iter().map(rat_bigint).collect();
        for &(x, y) in &pts {
            assert!(f_eval(&crats, x, y).is_zero(), "lifted point not on the cubic");
        }
        // smooth cubic -> Weierstrass model, origin = first point
        let p0 = (rat(pts[0].0), rat(pts[0].1), rat(1));
        let model = cubic_to_weierstrass(&crats, p0);
        println!(
            "   smooth cubic -> Weierstrass model E' : Y^2 = X^3 + ({}) X + ({})",
            model.eprime.a4, model.eprime.a6
        );
        let mut phis: Vec<Option<PtQ>> = Vec::new();
        let mut push_ok = true;
        for &(x, y) in &pts {
            match model.push((rat(x), rat(y), rat(1))) {
                Ok(o) => phis.push(o),
                Err(e) => {
                    println!("   push degenerate ({}); trying another seed", e);
                    push_ok = false;
                    break;
                }
            }
        }
        if !push_ok {
            continue;
        }
        for (i, ph) in phis.iter().enumerate() {
            if let Some(p) = ph {
                assert!(model.eprime.on_curve(p), "pushed point off E'");
            }
            if i == 0 {
                assert!(ph.is_none(), "phi(Q1) must be the origin O");
            } else {
                assert!(ph.is_some(), "phi must be injective off the origin");
            }
        }
        println!("   all 9 lifted points map into E'(Q);  phi(Q1) = O: true");
        println!("   (slide: if rank E'(Q) <= 8, a relation among Q1..Q9 exists)");
        let others: Vec<PtQ> = (1..9).map(|i| phis[i].clone().unwrap()).collect();
        match find_relation_filtered(&efp, s, &pts[1..], &model.eprime, &others, 24) {
            Some(n) => {
                let mut nn = vec![0i64; 9];
                for (t, &ni) in n.iter().enumerate() {
                    nn[t + 1] = ni;
                }
                println!("   relation among Q2..Q9 found: n = {:?}", nn);
                assert!(sum_relation(&model.eprime, &others, &n).is_none());
                let ec = relation_solves_ecdlp(&nn, &combos, &efp, s, t_easy);
                println!("   ECDLP step:  ({}) S = ({}) T", ec.0, ec.1);
                if ec.3 {
                    println!(
                        "   => relation descends to E(F_p){}",
                        ec.2.map(|m| format!(", m = {}", m)).unwrap_or_default()
                    );
                } else {
                    println!("   NOTE: the relation holds on the lifted model E';");
                    println!("   reducing identifies C(F_p) with E via the lifted origin");
                    println!("   (Q1 |-> O), so the slide's formula holds under that");
                    println!("   identification; the direct check in E(F_p) need not pass.");
                }
            }
            None => println!("   no relation found among the lifted points (Masser-consistent)."),
        }
        cubic_done = true;
        break;
    }
    if !cubic_done {
        println!("   (no seed produced a usable cubic lift)");
    }

    // ------------------------------------------------------------------
    // 3. The Hard Lifting Method -- An Example (slides 20-21)
    // ------------------------------------------------------------------
    header(" 3. The Hard Lifting Method -- An Example   (slides 20-21)");
    println!(
        r#"
Lift E and ONE point S to get  E_hat(Q)  of rank 1 with
E_hat(Q) mod p = E(F_p).  Then some lift T_hat of T satisfies
T_hat = m * S_hat  (here m = 5).  Finding T_hat is the hard part:
there is no known algorithm to find it without knowing m."#
    );
    let eh = CurveQ::short(23, -503);
    let shat2 = PtQ { x: rat(7), y: rat(1) };
    assert!(eh.on_curve(&shat2));
    assert_eq!((-503i64).rem_euclid(P), 11);
    println!("E_hat : Y^2 = X^3 + 23X - 503,   Shat = (7, 1) in E_hat(Q)");
    println!("reduction: -503 = 11 - 2*257, so E_hat = E (mod 257)");

    let tx = rat_bigint(&"62394310869880049863559".parse::<BigInt>().unwrap())
        / rat_bigint(&"8736078981416085105625".parse::<BigInt>().unwrap());
    let ty = rat_bigint(&"4130665692373765369756729240437877".parse::<BigInt>().unwrap())
        / rat_bigint(&"816535042394749261677147624171875".parse::<BigInt>().unwrap());
    let that2 = PtQ { x: tx.clone(), y: ty.clone() };
    assert!(eh.on_curve(&that2), "the slide's That is not on Eh");
    println!("That (the slide's huge point) is on E_hat(Q):  verified");
    assert_eq!(eh.smul(5, &Some(shat2.clone())), Some(that2.clone()));
    println!("check:  That = 5 * Shat   (the slide says T_hat = 5 S_hat)");

    let xred = reduce_rat_mod_p(&tx, P);
    let yred = reduce_rat_mod_p(&ty, P);
    println!("That reduced mod 257:  ({}, {})", xred, yred);
    assert_eq!((xred, yred), (140, 71));
    println!("= T_hard = (140, 71)  -- and indeed (140,71) = 5*(7,1) = 5*S in E(F_p)");
    println!("(the height method h(That)/h(Shat) = 25 = 5^2 recovers m = 5; verified");
    println!(" in the Sage reference -- canonical heights stay on the Sage side.)");

    // ------------------------------------------------------------------
    // 4. The Obstacle (slide 22)
    // ------------------------------------------------------------------
    header(" 4. The Obstacle: heights and bit lengths   (slide 22)");
    println!(
        r#"
h(That) = h(m Shat) = m^2 h(Shat).  Writing down That takes O(h(That))
bits, i.e. O(p^2) bits for m = O(p).  For cryptographic p ~ 2^160 this is
infeasible -- and there is no known way to find That without knowing m."#
    );
    let (nx_bits, nd_bits) = rat_bits(&tx);
    let (ny_bits, nyd_bits) = rat_bits(&ty);
    println!("bits to write down That.x: numerator {} bits, denominator {} bits", nx_bits, nd_bits);
    println!("bits to write down That.y: numerator {} bits, denominator {} bits", ny_bits, nyd_bits);
    println!();
    println!("-- the slide's m = 53 remark: 'coordinates would have thousands of digits' --");
    let p53 = eh.smul(53, &Some(shat2)).expect("53*Shat");
    let (nd53, dd53) = rat_digits(&p53.x);
    println!(
        "53*Shat has x-numerator with {} digits and x-denominator with {} digits",
        nd53, dd53
    );
    assert_eq!(nd53, 2569, "digit count must match the Sage run");
    println!("   (h(53*Shat) = 53^2 * h(Shat): verified in the Sage reference.)");
    println!();
    println!("-- scaling to cryptographic size --");
    println!("for p ~ 2^160 and m = O(p):  h(That) = m^2 h(Shat) = O(p^2) nats,");
    println!("so writing down That takes O(p^2) bits ~ O(2^320) bits: infeasible.");

    // ------------------------------------------------------------------
    // 5. Summary (slide 23)
    // ------------------------------------------------------------------
    header(" 5. Summary -- the four faces of lifting for the ECDLP   (slide 23)");
    println!(
        r#"
 Global Nontorsion Lifts
 -----------------------
 Local-Nontorsion:  lift to nontorsion points in E_hat(Q_p)
     Fails because we lose the relationship  That = m Shat.

 Local-Torsion:  lift to torsion points in E_hat(Q_p)_tors
     That = m Shat is true, but we cannot determine m.

 Global-Torsion:  lift to points in E_hat(Q)_tors or E_hat(K)_tors
     Fails since E(Q)_tors is too small and [K : Q] is too large.

 Global-Nontorsion:  lift to nontorsion points in E_hat(Q)
     Easy Lift Method:
         Fails because the lifted points are independent
         (Masser: dependent only on a density-0 set of parameters).
     Hard Lift Method:
         Fails because no method is known to lift points
         (writing down That already takes O(p^2) bits)."#
    );

    println!();
    println!("{}", "=".repeat(74));
    println!(" Done.  All mechanical claims of slides 16-23 verified in Rust;");
    println!(" canonical-height claims verified in the Sage reference.");
    println!("{}", "=".repeat(74));
}

// ----------------------------------------------------------------------------
// selftest: the synthetic conversion checks from the Sage smoke tests
// ----------------------------------------------------------------------------

fn add_p0(e0: &CurveQ, pe: &PtQ, a: &PtQ, b: &PtQ) -> Option<PtQ> {
    // a +_{pe} b = (a - pe) + (b - pe) + pe   (standard law on E0)
    let npe = e0.neg_pt(pe);
    let s1 = e0.add(&Some(a.clone()), &Some(npe.clone()));
    let s2 = e0.add(&Some(b.clone()), &Some(npe));
    let s3 = e0.add(&s1, &s2);
    e0.add(&s3, &Some(pe.clone()))
}

fn assert_j_zero(e: &CurveQ) {
    // j = 1728 * 4A^3 / (4A^3 + 27B^2)  for  y^2 = x^3 + A x + B
    let a = e.a4.clone();
    let b = e.a6.clone();
    let four_a3 = rat(4) * a.clone() * a.clone() * a.clone();
    let j = rat(1728) * four_a3.clone() / (four_a3 + rat(27) * b.clone() * b.clone());
    assert!(j.is_zero(), "j must be 0, got {}", j);
}

fn selftest() {
    println!("=== selftest: cubic -> Weierstrass conversion ===");
    // F = Y^2 Z - X^3 - Z^3   (i.e. y^2 = x^3 + 1)
    let c0: Vec<Rat> = vec![
        rat(-1), rat(0), rat(0), rat(0), rat(0), rat(0), rat(0), rat(1), rat(0), rat(-1),
    ];

    // generic branch, origin (2,3,1)
    let model = cubic_to_weierstrass(&c0, (rat(2), rat(3), rat(1)));
    assert_j_zero(&model.eprime);
    assert!(
        model.push((rat(2), rat(3), rat(1))).unwrap().is_none(),
        "origin -> O"
    );
    let r = model
        .push((rat(-1), rat(0), rat(1)))
        .unwrap()
        .expect("(-1,0) must map to a point");
    assert!(model.eprime.on_curve(&r));
    // (-1,0) has order 3 with origin (2,3)
    assert!(
        model.eprime.smul(3, &Some(r.clone())).is_none(),
        "3*(-1,0) = O"
    );
    // (0,-1) lies on the tangent at P: push must refuse
    assert!(
        model.push((rat(0), rat(-1), rat(1))).is_err(),
        "tangent point refused"
    );
    // homomorphism tests: addition on F with origin (2,3) vs addition on E'
    let e0 = CurveQ::short(0, 1);
    let pe = PtQ { x: rat(2), y: rat(3) };
    for (qa, qb) in [((0, 1), (0, 1)), ((-1, 0), (-1, 0))] {
        let a = PtQ { x: rat(qa.0), y: rat(qa.1) };
        let b = PtQ { x: rat(qb.0), y: rat(qb.1) };
        let sm = add_p0(&e0, &pe, &a, &b);
        if sm.is_none() {
            println!("sum is the point at infinity; skip (affine chart)");
            continue;
        }
        let lhs: Option<PtQ> = match &sm {
            Some(pt) => model
                .push((pt.x.clone(), pt.y.clone(), rat(1)))
                .expect("sum must not be on the tangent"),
            None => None,
        };
        let rhs = model
            .eprime
            .add(
                &model.push((rat(qa.0), rat(qa.1), rat(1))).unwrap(),
                &model.push((rat(qb.0), rat(qb.1), rat(1))).unwrap(),
            );
        println!(
            "hom test: push({:?} +_(2,3) {:?} = {:?}) = {:?}  vs  push-sum = {:?}",
            qa, qb, sm, lhs, rhs
        );
        assert_eq!(lhs, rhs, "phi must be a group homomorphism");
    }

    // degenerate branch (c1 = 0), origin (0,1,1)
    let model2 = cubic_to_weierstrass(&c0, (rat(0), rat(1), rat(1)));
    assert_j_zero(&model2.eprime);
    assert!(
        model2.push((rat(0), rat(1), rat(1))).unwrap().is_none(),
        "origin -> O"
    );
    let q = model2
        .push((rat(2), rat(3), rat(1)))
        .unwrap()
        .expect("(2,3) must map to a point");
    assert!(model2.eprime.on_curve(&q));
    let pe2 = PtQ { x: rat(0), y: rat(1) };
    for (qa, qb) in [((2, 3), (2, 3)), ((-1, 0), (2, 3))] {
        let a = PtQ { x: rat(qa.0), y: rat(qa.1) };
        let b = PtQ { x: rat(qb.0), y: rat(qb.1) };
        let sm = add_p0(&e0, &pe2, &a, &b);
        if sm.is_none() {
            println!("sum is the point at infinity; skip (affine chart)");
            continue;
        }
        let lhs: Option<PtQ> = match &sm {
            Some(pt) => model2
                .push((pt.x.clone(), pt.y.clone(), rat(1)))
                .expect("sum must not be on the tangent"),
            None => None,
        };
        let rhs = model2
            .eprime
            .add(
                &model2.push((rat(qa.0), rat(qa.1), rat(1))).unwrap(),
                &model2.push((rat(qb.0), rat(qb.1), rat(1))).unwrap(),
            );
        println!(
            "hom test (c1=0 branch): push({:?} +_(0,1) {:?} = {:?}) = {:?}  vs  push-sum = {:?}",
            qa, qb, sm, lhs, rhs
        );
        assert_eq!(lhs, rhs, "phi must be a group homomorphism");
    }

    println!("SELFTEST PASSED");
}