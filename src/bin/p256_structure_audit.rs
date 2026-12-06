//! `p256_structure_audit`: which CM / special-structure lead can pay on P-256?
//!
//! The CM/cover programme (`research/cm_cover_ecdlp_20261205`, C1-C20) closed
//! CM endomorphisms as scalars on `E(F_p)` (C1) and covers at the generic
//! exponent (C2), but its *positive* numbers (C12-C19) were measured on
//! `j = 0` curves.  This binary instantiates the gate on the incumbent, so
//! "does P-256 have that structure?" is answered by a certificate:
//!
//!   A. invariants: `j`, trace `t`, `D = t^2 - 4p`;
//!   B. CM gate: the squarefree part of `4p - t^2` exceeds 1e6, so every
//!      non-scalar endomorphism has degree > 250000 (generic case ~2^256);
//!   C. the one cubic structure: `psi_3 = (linear)(cubic)`, exactly one
//!      rational 3-isogeny, explicit Velu codomain verified pointwise;
//!   D. generic gates: `n` prime (Miller-Rabin), embedding degree > 20000;
//!   E. field structure: Solinas modulus, `2^96 || p + 1`, `p = 1 mod 3`.
//!
//! ```text
//! cargo run --release --bin p256_structure_audit
//! ```
//!
//! Every assertion below is checked in-process; `ANCHOR_*` are the regression
//! constants of the 2026-12-06 audit run (same numbers, Rust implementation).

use crypto_lib::cryptanalysis::chained_transfer::endo_census::{
    analyse, fundamental_discriminants, min_degree,
};
use crypto_lib::ecc::curve::CurveParams;
use crypto_lib::ecc::field::FieldElement;
use crypto_lib::ecc::point::Point;
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, ToPrimitive, Zero};

// ---------- regression constants of the audited P-256 instance ----------
const ANCHOR_T: &str = "89188191154553853111372247798585809583";
const ANCHOR_J: &str =
    "1198954424ebb0f8479de43131caece8ee0a9b13a558c21e0b2f74e3fcd36aa3";
const ANCHOR_X0: &str =
    "efdde3b32872a9effcf3b94cbf73aa7b39f9683ece9121b9852167f4e3da609b";
const ANCHOR_A2: &str =
    "9a59294dccd03abdabd2aacd1d0c3213e0b587fa84360aa25cc064f41fcc3683";
const ANCHOR_B2: &str =
    "66b757caa637be52fbbdca629ad0403972cf995d2b8cccb069e56326f3624dcb";

fn check(ok: bool, msg: &str) {
    println!("{} {}", if ok { "PASS" } else { "FAIL" }, msg);
    assert!(ok, "assertion failed: {msg}");
}

fn hex(v: &BigUint) -> String {
    format!("{v:x}")
}

// ---------- F_p polynomial helpers (low-to-high coefficients) ----------
type Poly = Vec<FieldElement>;

fn trim(a: &mut Poly) {
    while a.len() > 1 && a.last().map(|c| c.is_zero()).unwrap_or(true) {
        a.pop();
    }
}

fn deg(a: &Poly) -> usize {
    if a.is_empty() {
        0
    } else {
        a.len() - 1
    }
}

fn poly_rem(a: &Poly, m: &Poly) -> Poly {
    let mut r = a.clone();
    trim(&mut r);
    let dm = deg(m);
    let lc_inv = m[dm].inv().expect("monic-izable modulus");
    while !(r.len() == 1 && r[0].is_zero()) && deg(&r) >= dm {
        let dr = deg(&r);
        let coef = r[dr].mul(&lc_inv);
        let shift = dr - dm;
        for i in 0..=dm {
            let sub = coef.mul(&m[i]);
            r[shift + i] = r[shift + i].sub(&sub);
        }
        trim(&mut r);
    }
    r
}

fn poly_mulmod(a: &Poly, b: &Poly, m: &Poly) -> Poly {
    let mut prod = vec![FieldElement::zero(m[0].modulus.clone()); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            prod[i + j] = prod[i + j].add(&ai.mul(bj));
        }
    }
    poly_rem(&prod, m)
}

fn poly_gcd(a: &Poly, b: &Poly) -> Poly {
    let mut x = {
        let mut v = a.clone();
        trim(&mut v);
        v
    };
    let mut y = {
        let mut v = b.clone();
        trim(&mut v);
        v
    };
    while !(y.len() == 1 && y[0].is_zero()) {
        let r = poly_rem(&x, &y);
        x = y;
        y = r;
    }
    // normalise to monic
    let lc = x[deg(&x)].clone();
    let lc_inv = lc.inv().expect("nonzero leading coefficient");
    x.iter().map(|c| c.mul(&lc_inv)).collect()
}

fn poly_pow_mod_x(base: &Poly, exp: &BigUint, m: &Poly) -> Poly {
    let one = vec![FieldElement::one(m[0].modulus.clone())];
    let mut acc = one;
    let mut sq = poly_rem(base, m);
    for i in 0..exp.bits() {
        if exp.bit(i) {
            acc = poly_mulmod(&acc, &sq, m);
        }
        sq = poly_mulmod(&sq, &sq, m);
    }
    acc
}

// ---------- Miller-Rabin on a 256-bit BigUint ----------
fn is_probable_prime(n: &BigUint, bases: &[u64]) -> bool {
    if n < &BigUint::from(2u32) {
        return false;
    }
    let one = BigUint::one();
    let two = BigUint::from(2u32);
    let n_minus_1 = n - &one;
    let mut d = n_minus_1.clone();
    let mut r = 0u32;
    while (&d % &two).is_zero() {
        d /= &two;
        r += 1;
    }
    'base: for &b in bases {
        let base = BigUint::from(b);
        if &base % n == BigUint::zero() {
            continue;
        }
        let mut x = base.modpow(&d, n);
        if x == one || x == n_minus_1 {
            continue;
        }
        for _ in 0..r - 1 {
            x = x.modpow(&two, n);
            if x == n_minus_1 {
                continue 'base;
            }
        }
        return false;
    }
    true
}

fn main() {
    let c = CurveParams::p256();
    let p = c.p.clone();
    let n = c.n.clone();
    let b = c.b.clone();
    let a_fe = c.a_fe();
    let two = c.fe(BigUint::from(2u32));
    let three = c.fe(BigUint::from(3u32));
    let four = c.fe(BigUint::from(4u32));
    let six = c.fe(BigUint::from(6u32));
    let ten = c.fe(BigUint::from(10u32));
    let twelve = c.fe(BigUint::from(12u32));

    // ---------- A. invariants ----------
    println!("== A. curve invariants ==");
    let t: BigUint = &p + BigUint::one() - &n;
    println!("p = {}", hex(&p));
    println!("n = {}", hex(&n));
    println!(
        "t = p + 1 - n = {}  ({} bits, 2*sqrt(p) has {} bits)",
        t,
        t.bits(),
        2 * p.sqrt().bits()
    );
    check(&t > &BigUint::zero() && &t < &(p.sqrt() * 2u32 + 1u32), "Frobenius trace is in the Hasse interval");
    check(&(t.to_string()) == ANCHOR_T, "t matches the audited value");
    check((&n % 3u32) == BigUint::one(), "n = 1 mod 3 (no rational 3-torsion)");
    check((&n % 2u32) == BigUint::one(), "n is odd (no rational 2-torsion)");

    // j = 1728 * 4a^3 / (4a^3 + 27b^2); a is p-3, i.e. -3.
    let a_cubed = a_fe.mul(&a_fe).mul(&a_fe);
    let four_a3 = four.mul(&a_cubed);
    let bb = c.fe(b.clone()).mul(&c.fe(b.clone()));
    let den = four_a3.add(&c.fe(BigUint::from(27u32)).mul(&bb));
    check(!den.is_zero(), "4a^3 + 27b^2 != 0 (smooth curve)");
    let j = c.fe(BigUint::from(1728u32)).mul(&four_a3).mul(&den.inv().unwrap());
    println!("j = {}", hex(&j.value));
    check(!j.is_zero(), "j != 0 (Aut(E) = {+-1}, no order-3/6 automorphism)");
    check(j.value != BigUint::from(1728u32), "j != 1728 (no order-4 automorphism)");
    check(hex(&j.value) == ANCHOR_J, "j matches the audited value");

    let t_int = BigInt::from_biguint(Sign::Plus, t.clone());
    let p_int = BigInt::from_biguint(Sign::Plus, p.clone());
    let delta = &t_int * &t_int - BigInt::from(4) * &p_int;
    println!("D = t^2 - 4p = {}", delta);
    check(delta.sign() == Sign::Minus, "D < 0 (ordinary curve)");
    let dmod4 = (((&delta % BigInt::from(4)) + BigInt::from(4)) % BigInt::from(4)).to_i64().unwrap();
    check(dmod4 == 1, "D = 1 mod 4 (t odd, 4p = 0 mod 4)");
    let f_abs = -delta.clone();
    let f_big = f_abs.to_biguint().expect("positive");

    // ---------- B. the CM gate ----------
    println!("\n== B. small CM discriminant scan ==");
    // `analyse` uses the repo's endomorphism census: it tests `D / d` for a
    // perfect square for every fundamental discriminant d with |d| <= bound.
    let small = fundamental_discriminants(100_000);
    let an = analyse(&p_int, &t_int, &small);
    println!(
        "endo_census::analyse (|d| <= 100000): supersingular={} d_k={:?} bound={}",
        an.supersingular, an.d_k, an.bound
    );
    check(!an.supersingular, "not supersingular");
    check(an.d_k.is_none(), "no fundamental |d| <= 100000 has D/d a perfect square");

    // Exhaustive small-prime part up to 1e6.  The squarefree part s of |D| is
    // <= 1e6 iff s is a product of primes <= 1e6 with odd exponent and the
    // remaining cofactor is a perfect square; otherwise s > 1e6.
    const LIM: u64 = 1_000_000;
    let mut is_comp = vec![false; (LIM + 1) as usize];
    let mut primes: Vec<u64> = Vec::new();
    let mut i = 2u64;
    while i <= LIM {
        if !is_comp[i as usize] {
            primes.push(i);
            let mut mlt = i * i;
            while mlt <= LIM {
                is_comp[mlt as usize] = true;
                mlt += i;
            }
        }
        i += 1;
    }
    let mut cof = f_big.clone();
    let mut s_odd = BigUint::one();
    for &q in &primes {
        let qq = BigUint::from(q);
        let mut e = 0u32;
        while (&cof % &qq).is_zero() {
            cof /= &qq;
            e += 1;
        }
        if e % 2 == 1 {
            s_odd *= &qq;
        }
    }
    let cof_is_square = {
        let r = cof.sqrt();
        &r * &r == cof
    };
    println!("odd small-prime product S = {s_odd}");
    println!(
        "cofactor after trial division to 1e6: {} bits, perfect square = {cof_is_square}",
        cof.bits()
    );
    let squarefree_le_1e6 = &s_odd <= &BigUint::from(LIM) && cof_is_square;
    check(!squarefree_le_1e6, "squarefree part of 4p - t^2 exceeds 1e6 (exhaustive)");
    let bound_deg = min_degree(-(LIM as i64));
    println!("min_degree(-1e6) = {bound_deg}; so every non-scalar endomorphism has degree > {bound_deg}");
    let generic = ((&f_big + BigUint::one()) / 4u32).to_str_radix(10);
    println!("if Z[pi] is maximal (generic): (|D|+1)/4 = {generic}");
    check(generic == "113803455850000939221184217417134865912224979432774427118812385991533214195479",
        "(|D|+1)/4 matches the audited value");

    // ---------- C. the one rational 3-isogeny ----------
    println!("\n== C. the one rational 3-isogeny ==");
    let a2_coef = a_fe.mul(&a_fe); // a^2
    let psi3: Poly = vec![
        a2_coef.neg(),                                  // -a^2
        twelve.mul(&c.fe(b.clone())),                   // 12 b
        six.mul(&a_fe),                                 // 6 a
        FieldElement::zero(p.clone()),                  // 0
        three.clone(),                                  // 3
    ];
    // x^p mod psi_3, then gcd(psi_3, x^p - x): the linear factors are the
    // x-coordinates of the rational 3-isogeny kernels.
    let x_poly: Poly = vec![FieldElement::zero(p.clone()), FieldElement::one(p.clone())];
    let xp = poly_pow_mod_x(&x_poly, &p, &psi3);
    let mut num: Poly = xp.clone();
    if num.len() < 2 {
        num.resize(2, FieldElement::zero(p.clone()));
    }
    num[1] = num[1].sub(&FieldElement::one(p.clone()));
    trim(&mut num);
    let g = poly_gcd(&psi3, &num);
    println!("deg gcd(psi_3, x^p - x) = {}", deg(&g));
    check(deg(&g) == 1, "exactly one linear factor: one rational 3-isogeny");
    let x0 = g[0].neg().mul(&g[1].inv().unwrap());
    println!("kernel x-coordinate x0 = {}", hex(&x0.value));
    check(hex(&x0.value) == ANCHOR_X0, "x0 matches the audited value");

    let f0 = x0.mul(&x0).mul(&x0).add(&a_fe.mul(&x0)).add(&c.fe(b.clone()));
    let legendre = f0.pow(&((&p - BigUint::one()) / 2u32));
    let f0_is_square = legendre.value == BigUint::one();
    println!("f(x0) square? {f0_is_square}");
    check(!f0_is_square, "f(x0) is a non-residue: kernel over F_p^2, no rational 3-torsion");

    // Velu for kernel {O, +-P}: T = 6x0^2 + 2a, U = 4 f(x0), a' = a - 5T.
    let tq = six.mul(&x0.mul(&x0)).add(&two.mul(&a_fe));
    let uq = four.mul(&f0);
    let a2p = a_fe.sub(&ten.mul(&three.mul(&x0.mul(&x0)).add(&a_fe)));

    let phi = |pt: &Point| -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => {
                let d = x.sub(&x0);
                if d.is_zero() {
                    return Point::Infinity;
                }
                let inv = d.inv().unwrap();
                let d2 = d.mul(&d);
                let x2 = x.add(&tq.mul(&inv)).add(&uq.mul(&d2.inv().unwrap()));
                let y2 = y.mul(
                    &FieldElement::one(p.clone())
                        .sub(&tq.mul(&d2.inv().unwrap()))
                        .sub(&two.mul(&uq).mul(&inv.mul(&inv).mul(&inv))),
                );
                Point::Affine { x: x2, y: y2 }
            }
        }
    };

    // find points on E: x = 7, 99, 4242, 90210 (advance until a square)
    let mut pts: Vec<Point> = Vec::new();
    for seed in [7u64, 99, 4242, 90210, 1234567] {
        let mut xx = BigUint::from(seed);
        loop {
            let xf = c.fe(xx.clone());
            let rhs = xf.mul(&xf).mul(&xf).add(&a_fe.mul(&xf)).add(&c.fe(b.clone()));
            let yf = rhs.pow(&((&p + BigUint::one()) / 4u32)); // p = 3 mod 4
            if yf.mul(&yf).value == rhs.value {
                pts.push(Point::Affine { x: xf, y: yf });
                break;
            }
            xx += BigUint::one();
        }
    }
    // b' is fixed by one image; it is a property of E', not of the fit point.
    let (b2_val, a2_val) = {
        let img = phi(&pts[0]);
        let (xi, yi) = match &img {
            Point::Affine { x, y } => (x.clone(), y.clone()),
            Point::Infinity => panic!("phi(P) = O for a non-kernel point"),
        };
        let b2 = yi.mul(&yi).sub(&xi.mul(&xi).mul(&xi)).sub(&a2p.mul(&xi));
        (b2, a2p.clone())
    };
    println!("codomain E': a' = {}", hex(&a2_val.value));
    println!("             b' = {}", hex(&b2_val.value));
    check(hex(&a2_val.value) == ANCHOR_A2, "a' matches the audited value");
    check(hex(&b2_val.value) == ANCHOR_B2, "b' matches the audited value");

    let on_e2 = |q: &Point| -> bool {
        match q {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                y.mul(y).value
                    == x.mul(x).mul(x).add(&a2_val.mul(x)).add(&b2_val).value
            }
        }
    };
    check(
        pts.iter().all(|q| on_e2(&phi(q))),
        "phi maps E(F_p) into E'(F_p) (5 points)",
    );
    let mut hom = true;
    for i in 0..pts.len() {
        for j in (i + 1)..pts.len() {
            let lhs = phi(&pts[i].add(&pts[j], &a_fe));
            let rhs = phi(&pts[i]).add(&phi(&pts[j]), &a2_val);
            hom &= lhs == rhs;
        }
    }
    check(hom, "phi is a group homomorphism on all tested pairs");
    check(
        pts.iter().all(|q| phi(q).scalar_mul_vartime(&n, &a2_val) == Point::Infinity),
        "[n] phi(Q) = O: E'(F_p) has order n, so phi is a bijection",
    );
    println!("=> the DLP instance transfers verbatim: kP = Q  =>  k phi(P) = phi(Q)");

    // ---------- D. generic gates ----------
    println!("\n== D. generic-attack gates ==");
    let bases: Vec<u64> = primes.iter().copied().take(40).collect();
    check(is_probable_prime(&n, &bases), "n passes 40-base Miller-Rabin (bases = first 40 primes)");
    let mut pk = &p % &n;
    let mut k = 1usize;
    while pk != BigUint::one() && k <= 20_000 {
        pk = pk * &p % &n;
        k += 1;
    }
    println!("embedding degree: {}", if pk == BigUint::one() { k.to_string() } else { "> 20000".into() });
    check(pk != BigUint::one(), "embedding degree > 20000 -> MOV / Frey-Ruck closed");

    // ---------- E. field-specific structure ----------
    println!("\n== E. field-specific structure ==");
    println!(
        "p mod 3 = {}, p mod 4 = {}, p mod 8 = {}",
        &p % 3u32,
        &p % 4u32,
        &p % 8u32
    );
    let v2 = (&p + BigUint::one()).trailing_zeros().unwrap_or(0);
    let mut pm1 = &p - BigUint::one();
    let mut v3 = 0u32;
    while (&pm1 % 3u32).is_zero() {
        pm1 /= 3u32;
        v3 += 1;
    }
    println!("v2(p+1) = {v2}   (p + 1 = 2^96 * odd)");
    println!("v3(p-1) = {v3},  v2(p-1) = {}", (&p - BigUint::one()).trailing_zeros().unwrap_or(0));
    check(v2 == 96, "2^96 exactly divides p+1 (Solinas form)");
    check((&p % 3u32) == BigUint::one(), "p = 1 mod 3 (cube root of unity in F_p)");
    println!("p = 2^256 - 2^224 + 2^192 + 2^96 - 1 (Solinas); every lead above is");
    println!("multiplication-count, so sparsity changes bit-cost constants only.");
    println!("\nALL CHECKS PASSED");
}
