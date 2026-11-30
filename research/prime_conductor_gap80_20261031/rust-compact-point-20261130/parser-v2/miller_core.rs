//! Unqualified coordinate-input prototype. Independent geometry controls and
//! general cover/duality certificates are separate obligations. No PCC claim.
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{cell::Cell, env, error::Error, fs, io::Write};

type Result<T> = std::result::Result<T, Box<dyn Error>>;
fn require(b: bool, msg: &str) -> Result<()> {
    if b {
        Ok(())
    } else {
        Err(msg.into())
    }
}
fn decimal(s: &str) -> Result<BigUint> {
    require(
        !s.is_empty() && s.bytes().all(|x| x.is_ascii_digit()),
        "nondecimal integer",
    )?;
    Ok(BigUint::parse_bytes(s.as_bytes(), 10).ok_or("integer parse")?)
}
fn inverse_mod(a: &BigUint, m: &BigUint) -> Result<BigUint> {
    require(m > &BigUint::one(), "invalid inverse modulus")?;
    let mm = BigInt::from(m.clone());
    let (mut r0, mut r1) = (mm.clone(), BigInt::from(a % m));
    let (mut t0, mut t1) = (BigInt::zero(), BigInt::one());
    while !r1.is_zero() {
        let q = &r0 / &r1;
        let r2 = &r0 - &q * &r1;
        let t2 = &t0 - &q * &t1;
        (r0, r1) = (r1, r2);
        (t0, t1) = (t1, t2);
    }
    require(r0 == BigInt::one(), "noninvertible integer")?;
    t0 %= &mm;
    if t0.sign() == Sign::Minus {
        t0 += &mm;
    }
    Ok(t0.to_biguint().ok_or("inverse sign")?)
}

#[derive(Clone, Copy, Default, Serialize)]
struct Counts {
    fp_add_calls: u64,
    fp_sub_calls: u64,
    fp_mul_calls_including_pow: u64,
    fp_inverse_calls_including_verification: u64,
    fp2_mul_calls_composed_of_fp_calls: u64,
    affine_group_add_calls_including_doubling: u64,
    miller_step_calls: u64,
}
impl Counts {
    fn delta(self, b: Self) -> Self {
        Self {
            fp_add_calls: self.fp_add_calls - b.fp_add_calls,
            fp_sub_calls: self.fp_sub_calls - b.fp_sub_calls,
            fp_mul_calls_including_pow: self.fp_mul_calls_including_pow
                - b.fp_mul_calls_including_pow,
            fp_inverse_calls_including_verification: self.fp_inverse_calls_including_verification
                - b.fp_inverse_calls_including_verification,
            fp2_mul_calls_composed_of_fp_calls: self.fp2_mul_calls_composed_of_fp_calls
                - b.fp2_mul_calls_composed_of_fp_calls,
            affine_group_add_calls_including_doubling: self
                .affine_group_add_calls_including_doubling
                - b.affine_group_add_calls_including_doubling,
            miller_step_calls: self.miller_step_calls - b.miller_step_calls,
        }
    }
}
struct Field {
    p: BigUint,
    d: BigUint,
    counts: Cell<Counts>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
struct Fp2 {
    a: BigUint,
    b: BigUint,
}
impl Field {
    fn add(&self, a: &BigUint, b: &BigUint) -> BigUint {
        let mut c = self.counts.get();
        c.fp_add_calls += 1;
        self.counts.set(c);
        (a + b) % &self.p
    }
    fn sub(&self, a: &BigUint, b: &BigUint) -> BigUint {
        let mut c = self.counts.get();
        c.fp_sub_calls += 1;
        self.counts.set(c);
        if a >= b {
            a - b
        } else {
            &self.p - (b - a)
        }
    }
    fn mul(&self, a: &BigUint, b: &BigUint) -> BigUint {
        let mut c = self.counts.get();
        c.fp_mul_calls_including_pow += 1;
        self.counts.set(c);
        a * b % &self.p
    }
    fn pow(&self, a: &BigUint, e: &BigUint) -> BigUint {
        let mut v = BigUint::one();
        let mut b = a.clone();
        for i in 0..e.bits() {
            if e.bit(i) {
                v = self.mul(&v, &b);
            }
            if i + 1 < e.bits() {
                b = self.mul(&b, &b);
            }
        }
        v
    }
    fn inv(&self, a: &BigUint) -> Result<BigUint> {
        require(!a.is_zero(), "zero field inverse")?;
        let mut c = self.counts.get();
        c.fp_inverse_calls_including_verification += 1;
        self.counts.set(c);
        let v = self.pow(a, &(&self.p - 2u32));
        require(
            self.mul(a, &v).is_one(),
            "field inverse check; prime certificate required",
        )?;
        Ok(v)
    }
    fn mul2(&self, x: &Fp2, y: &Fp2) -> Fp2 {
        let mut c = self.counts.get();
        c.fp2_mul_calls_composed_of_fp_calls += 1;
        self.counts.set(c);
        Fp2 {
            a: self.add(
                &self.mul(&x.a, &y.a),
                &self.mul(&self.d, &self.mul(&x.b, &y.b)),
            ),
            b: self.add(&self.mul(&x.a, &y.b), &self.mul(&x.b, &y.a)),
        }
    }
    fn pow2(&self, x: &Fp2, e: &BigUint) -> Fp2 {
        let mut v = Fp2 {
            a: BigUint::one(),
            b: BigUint::zero(),
        };
        let mut b = x.clone();
        for i in 0..e.bits() {
            if e.bit(i) {
                v = self.mul2(&v, &b);
            }
            if i + 1 < e.bits() {
                b = self.mul2(&b, &b);
            }
        }
        v
    }
    fn scale2(&self, x: &Fp2, a: &BigUint) -> Fp2 {
        Fp2 {
            a: self.mul(&x.a, a),
            b: self.mul(&x.b, a),
        }
    }
    fn norm2(&self, x: &Fp2) -> BigUint {
        self.sub(
            &self.mul(&x.a, &x.a),
            &self.mul(&self.d, &self.mul(&x.b, &x.b)),
        )
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
struct Affine {
    x: BigUint,
    y: BigUint,
}
type Point = Option<Affine>;
#[derive(Clone)]
struct Curve {
    a: BigUint,
    b: BigUint,
}
impl Curve {
    fn member(&self, f: &Field, p: &Affine) -> bool {
        if p.x >= f.p || p.y >= f.p {
            return false;
        }
        f.mul(&p.y, &p.y)
            == f.add(
                &f.add(&f.mul(&f.mul(&p.x, &p.x), &p.x), &f.mul(&self.a, &p.x)),
                &self.b,
            )
    }
    fn add(&self, f: &Field, p: &Point, q: &Point) -> Result<Point> {
        let mut c = f.counts.get();
        c.affine_group_add_calls_including_doubling += 1;
        f.counts.set(c);
        let (p, q) = match (p, q) {
            (None, _) => return Ok(q.clone()),
            (_, None) => return Ok(p.clone()),
            (Some(p), Some(q)) => (p, q),
        };
        if p.x == q.x && f.add(&p.y, &q.y).is_zero() {
            return Ok(None);
        }
        let (num, den) = if p == q {
            (
                f.add(&f.mul(&BigUint::from(3u32), &f.mul(&p.x, &p.x)), &self.a),
                f.add(&p.y, &p.y),
            )
        } else {
            (f.sub(&q.y, &p.y), f.sub(&q.x, &p.x))
        };
        let lambda = f.mul(&num, &f.inv(&den)?);
        let x = f.sub(&f.sub(&f.mul(&lambda, &lambda), &p.x), &q.x);
        let y = f.sub(&f.mul(&lambda, &f.sub(&p.x, &x)), &p.y);
        Ok(Some(Affine { x, y }))
    }
    fn scalar(&self, f: &Field, p: &Point, n: &BigUint) -> Result<Point> {
        let mut r = None;
        let mut b = p.clone();
        for i in 0..n.bits() {
            if n.bit(i) {
                r = self.add(f, &r, &b)?;
            }
            if i + 1 < n.bits() {
                b = self.add(f, &b, &b)?;
            }
        }
        Ok(r)
    }
}
#[derive(Serialize)]
#[serde(tag = "kind")]
enum Line {
    Vertical {
        x: String,
    },
    Ratio {
        lambda: String,
        beta: String,
        denominator_x: String,
    },
}
struct Step {
    square: bool,
    line: NativeLine,
}
enum NativeLine {
    Vertical(BigUint),
    Ratio {
        lambda: BigUint,
        beta: BigUint,
        denominator_x: BigUint,
    },
}
#[derive(Serialize)]
struct StepOutput {
    square_before: bool,
    line: Line,
}
impl Step {
    fn output(&self) -> StepOutput {
        StepOutput {
            square_before: self.square,
            line: match &self.line {
                NativeLine::Vertical(x) => Line::Vertical { x: x.to_string() },
                NativeLine::Ratio {
                    lambda,
                    beta,
                    denominator_x,
                } => Line::Ratio {
                    lambda: lambda.to_string(),
                    beta: beta.to_string(),
                    denominator_x: denominator_x.to_string(),
                },
            },
        }
    }
}
fn make_line(f: &Field, t: &Curve, a: &Affine, b: &Affine, square: bool) -> Result<(Step, Point)> {
    if a.x == b.x && f.add(&a.y, &b.y).is_zero() {
        return Ok((
            Step {
                square,
                line: NativeLine::Vertical(a.x.clone()),
            },
            None,
        ));
    }
    let (num, den) = if a == b {
        (
            f.add(&f.mul(&BigUint::from(3u32), &f.mul(&a.x, &a.x)), &t.a),
            f.add(&a.y, &a.y),
        )
    } else {
        (f.sub(&b.y, &a.y), f.sub(&b.x, &a.x))
    };
    let lambda = f.mul(&num, &f.inv(&den)?);
    let beta = f.sub(&a.y, &f.mul(&lambda, &a.x));
    let x = f.sub(&f.sub(&f.mul(&lambda, &lambda), &a.x), &b.x);
    let y = f.sub(&f.mul(&lambda, &f.sub(&a.x, &x)), &a.y);
    let sum = Some(Affine { x: x.clone(), y });
    Ok((
        Step {
            square,
            line: NativeLine::Ratio {
                lambda,
                beta,
                denominator_x: x,
            },
        },
        sum,
    ))
}
fn compile_program(f: &Field, t: &Curve, kernel: &Affine, ell: &BigUint) -> Result<Vec<Step>> {
    let mut p = Some(kernel.clone());
    let mut steps = Vec::new();
    for bit in (0..ell.bits() - 1).rev() {
        let a = p.as_ref().ok_or("unexpected Miller prefix infinity")?;
        let (step, next) = make_line(f, t, a, a, true)?;
        steps.push(step);
        p = next;
        if ell.bit(bit) {
            let a = p.as_ref().ok_or("unexpected Miller addition infinity")?;
            let (step, next) = make_line(f, t, a, kernel, false)?;
            steps.push(step);
            p = next;
        }
    }
    require(p.is_none(), "Miller endpoint is not ell*K=O")?;
    Ok(steps)
}
fn miller(f: &Field, program: &[Step], x: &BigUint, c: &BigUint) -> Result<Fp2> {
    let mut num = Fp2 {
        a: BigUint::one(),
        b: BigUint::zero(),
    };
    let mut den = BigUint::one();
    for step in program {
        let mut counts = f.counts.get();
        counts.miller_step_calls += 1;
        f.counts.set(counts);
        if step.square {
            num = f.mul2(&num, &num);
            den = f.mul(&den, &den);
        }
        match &step.line {
            NativeLine::Vertical(xa) => {
                let v = f.sub(x, xa);
                require(!v.is_zero(), "zero Miller vertical")?;
                num = f.scale2(&num, &v);
            }
            NativeLine::Ratio {
                lambda,
                beta,
                denominator_x,
            } => {
                let line = Fp2 {
                    a: f.add(&f.mul(lambda, x), beta),
                    b: f.sub(&BigUint::zero(), c),
                };
                require(!line.a.is_zero() || !line.b.is_zero(), "zero Miller line")?;
                let v = f.sub(x, denominator_x);
                require(!v.is_zero(), "zero Miller denominator")?;
                num = f.mul2(&num, &line);
                den = f.mul(&den, &v);
            }
        }
    }
    Ok(f.scale2(&num, &f.inv(&den)?))
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    schema: String,
    source_object_uid: String,
    cover_object_uid: String,
    p: String,
    ell: String,
    d: String,
    source: [String; 2],
    auxiliary: [String; 2],
    kernel: [String; 2],
    subgroup_order: String,
    source_group_order: String,
    points: Vec<[String; 2]>,
    external_parameter_certificate: String,
}
fn pair(p: &Affine) -> [String; 2] {
    [p.x.to_string(), p.y.to_string()]
}
fn read_pair(v: &[String; 2]) -> Result<Affine> {
    Ok(Affine {
        x: decimal(&v[0])?,
        y: decimal(&v[1])?,
    })
}
struct Context {
    f: Field,
    source: Curve,
    auxiliary: Curve,
    kernel: Affine,
    ell: BigUint,
    q: BigUint,
    order: BigUint,
    inv_d: BigUint,
    e: BigUint,
    k: BigUint,
    program: Vec<Step>,
}
#[derive(Serialize)]
struct Image {
    source_point: [String; 2],
    cover_x_c_a_b: [String; 4],
    dual_projection: [String; 2],
    miller_value_real_imag: [String; 2],
    prescribed_norm: String,
    local_equations_pass: bool,
    counters_including_input_validation_and_root_checks: Counts,
}
impl Context {
    fn new(input: &Input) -> Result<Self> {
        require(
            input.schema == "conductor.miller-coordinate-input/v1",
            "wrong input schema",
        )?;
        require(
            !input.source_object_uid.is_empty()
                && !input.cover_object_uid.is_empty()
                && input.source_object_uid != input.cover_object_uid,
            "distinct object identifiers required",
        )?;
        require(
            !input.external_parameter_certificate.is_empty(),
            "external prime/count/CM certificate reference required",
        )?;
        let p = decimal(&input.p)?;
        let ell = decimal(&input.ell)?;
        let d = decimal(&input.d)?;
        require(
            p.bits() <= 256 && ell.bits() <= 120 && p > BigUint::from(3u32) && p.bit(0),
            "bounded odd field requirement",
        )?;
        require(
            ell > BigUint::from(2u32) && ell.bit(0) && (&p - 1u32) % &ell == BigUint::zero(),
            "odd ell dividing p-1 required",
        )?;
        require(!d.is_zero() && d < p, "canonical nonzero twist parameter")?;
        let f = Field {
            p,
            d,
            counts: Cell::new(Counts::default()),
        };
        require(
            f.pow(&f.d, &((&f.p - 1u32) / 2u32)) == &f.p - 1u32,
            "twist parameter is not a nonsquare",
        )?;
        let source = Curve {
            a: decimal(&input.source[0])?,
            b: decimal(&input.source[1])?,
        };
        let auxiliary = Curve {
            a: decimal(&input.auxiliary[0])?,
            b: decimal(&input.auxiliary[1])?,
        };
        require(
            [&source.a, &source.b, &auxiliary.a, &auxiliary.b]
                .iter()
                .all(|x| *x < &f.p),
            "noncanonical curve coefficient",
        )?;
        for curve in [&source, &auxiliary] {
            let disc = f.add(
                &f.mul(&BigUint::from(4u32), &f.pow(&curve.a, &BigUint::from(3u32))),
                &f.mul(&BigUint::from(27u32), &f.mul(&curve.b, &curve.b)),
            );
            require(!disc.is_zero(), "singular curve")?;
        }
        let d2 = f.mul(&f.d, &f.d);
        require(
            source.a == f.mul(&d2, &auxiliary.a)
                && source.b == f.mul(&f.mul(&d2, &f.d), &auxiliary.b),
            "source is not declared quadratic twist",
        )?;
        let kernel = read_pair(&input.kernel)?;
        require(auxiliary.member(&f, &kernel), "kernel off auxiliary curve")?;
        require(
            auxiliary.scalar(&f, &Some(kernel.clone()), &ell)?.is_none(),
            "kernel not ell-annihilated",
        )?;
        let q = decimal(&input.subgroup_order)?;
        let order = decimal(&input.source_group_order)?;
        require(
            q > BigUint::from(2u32) && order >= q && &order % &q == BigUint::zero(),
            "invalid subgroup/order relation",
        )?;
        inverse_mod(&ell, &order)?;
        let e = inverse_mod(&ell, &(&f.p + 1u32))?;
        let k = (&ell * &e - 1u32) / (&f.p + 1u32);
        let inv_d = f.inv(&f.d)?;
        let program = compile_program(&f, &auxiliary, &kernel, &ell)?;
        Ok(Self {
            f,
            source,
            auxiliary,
            kernel,
            ell,
            q,
            order,
            inv_d,
            e,
            k,
            program,
        })
    }
    // This interface has no scalar, generator marking or target logarithm input.
    fn evaluate_point(&self, p: &Affine) -> Result<Image> {
        let f = &self.f;
        let before = f.counts.get();
        require(self.source.member(f, p), "source point off curve")?;
        let point = Some(p.clone());
        require(
            self.source.scalar(f, &point, &self.q)?.is_none()
                && self.source.scalar(f, &point, &self.order)?.is_none(),
            "point outside declared subgroup/order",
        )?;
        let r = self
            .source
            .scalar(f, &point, &self.ell)?
            .ok_or("nonzero source point maps to origin")?;
        let x = f.mul(&r.x, &self.inv_d);
        let c = f.mul(&r.y, &f.mul(&self.inv_d, &self.inv_d));
        let a = miller(f, &self.program, &x, &c)?;
        let n = f.sub(&self.kernel.x, &x);
        require(!n.is_zero(), "zero prescribed norm")?;
        require(
            f.norm2(&a) == f.pow(&n, &self.ell),
            "Miller norm identity fails",
        )?;
        let scalar = f.inv(&f.pow(&n, &self.k))?;
        let z = f.scale2(&f.pow2(&a, &self.e), &scalar);
        require(
            f.pow2(&z, &self.ell) == a && f.norm2(&z) == n,
            "cover root/norm verification fails",
        )?;
        require(
            f.mul(&f.d, &f.mul(&c, &c))
                == f.add(
                    &f.add(&f.mul(&f.mul(&x, &x), &x), &f.mul(&self.auxiliary.a, &x)),
                    &self.auxiliary.b,
                ),
            "auxiliary source equation fails",
        )?;
        Ok(Image {
            source_point: pair(p),
            cover_x_c_a_b: [
                x.to_string(),
                c.to_string(),
                z.a.to_string(),
                z.b.to_string(),
            ],
            dual_projection: pair(&r),
            miller_value_real_imag: [a.a.to_string(), a.b.to_string()],
            prescribed_norm: n.to_string(),
            local_equations_pass: true,
            counters_including_input_validation_and_root_checks: f.counts.get().delta(before),
        })
    }
}
fn run() -> Result<()> {
    let args: Vec<String> = env::args().collect();
    require(
        args.len() == 5 && args[1] == "--input" && args[3] == "--out",
        "usage: conductor-miller-cover-prototype --input FILE --out NEWFILE",
    )?;
    require(
        !std::path::Path::new(&args[4]).exists(),
        "refuse to overwrite output",
    )?;
    let bytes = fs::read(&args[2])?;
    let input: Input = serde_json::from_slice(&bytes)?;
    require(
        !input.points.is_empty() && input.points.len() <= 4096,
        "point count outside bounded interface",
    )?;
    let ctx = Context::new(&input)?;
    let setup = ctx.f.counts.get();
    let mut images = Vec::new();
    let mut partial = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(format!("{}.partial.jsonl", &args[4]))?;
    for row in &input.points {
        let image = ctx.evaluate_point(&read_pair(row)?)?;
        serde_json::to_writer(&mut partial, &image)?;
        writeln!(&mut partial)?;
        partial.flush()?;
        images.push(image);
    }
    let result = serde_json::json!({
        "schema":"conductor.miller-cover-prototype-output/v1",
        "status":"local_equations_checked_independent_geometry_pending",
        "input_sha256":hex::encode(Sha256::digest(&bytes)),
        "source_object_uid":input.source_object_uid,
        "cover_object_uid":input.cover_object_uid,
        "arithmetic_source_uid":input.source_object_uid,
        "external_parameter_certificate":input.external_parameter_certificate,
        "p":input.p,"ell":input.ell,"d":input.d,"source":input.source,"auxiliary":input.auxiliary,"kernel":input.kernel,
        "subgroup_order":input.subgroup_order,"source_group_order":input.source_group_order,
        "target_presentation":"smooth pointed normalization of d*C²=X³+aT*X+bT; (A+sB)^ell=f_ell,K(X,sC); A²-dB²=-(X-xK), s²=d; O branch Z*t=1",
        "working_field":"Fp2=s²-d; source and descended cover defined over Fp",
        "miller_normalization":"t=-x/y; monic numerator yA+lambda*(X-xA)-Y; positive vertical X-xA",
        "miller_program":ctx.program.iter().map(Step::output).collect::<Vec<_>>(),
        "norm_root_exponents":{"e":ctx.e.to_string(),"k":ctx.k.to_string()},
        "images":images,"setup_counters":setup,"total_counters":ctx.f.counts.get(),
        "counter_semantics":"unpriced API calls; Fp2/group/power counters overlap constituent Fp calls; BigUint parse/alloc/compare/mod-reduction work is not separately priced; no bit-work or timing claim",
        "certified_End_conductor_target":null,"target_Weierstrass_coefficients":null,
        "independently_verified":false,"ECDLP_measured":false,"original80bit_goal_complete":false
    });
    fs::write(&args[4], serde_json::to_vec_pretty(&result)?)?;
    println!("LOCAL EQUATIONS ONLY; independent geometry and general quotient certificate pending");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR: {e}");
        std::process::exit(2);
    }
}

include!("compact_api.rs");
