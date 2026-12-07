//! Independent line-geometry, divisor, and norm-factor verifier. No DLP solver.
use num_bigint::BigUint as B;
use num_traits::{One, Zero};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs};
type R<T> = Result<T, String>;
type Point = Option<(B, B)>;
fn need(b: bool, msg: &str) -> R<()> {
    if b {
        Ok(())
    } else {
        Err(msg.into())
    }
}
fn number(v: &Value) -> R<B> {
    let s = v.as_str().ok_or("decimal string")?;
    need(
        !s.is_empty() && s.bytes().all(|x| x.is_ascii_digit()) && (s == "0" || !s.starts_with('0')),
        "canonical decimal",
    )?;
    s.parse().map_err(|_| "decimal parse".into())
}
struct Field {
    p: B,
}
impl Field {
    fn sub(&self, a: &B, b: &B) -> B {
        (a + &self.p - b) % &self.p
    }
    fn mul(&self, a: &B, b: &B) -> B {
        a * b % &self.p
    }
    fn add(&self, a: &B, b: &B) -> B {
        (a + b) % &self.p
    }
    fn n(&self, a: u32) -> B {
        B::from(a) % &self.p
    }
    fn inv(&self, a: &B) -> R<B> {
        need(!a.is_zero(), "zero inverse")?;
        let r = a.modpow(&(&self.p - B::from(2u32)), &self.p);
        need(self.mul(a, &r) == B::one(), "inverse verification")?;
        Ok(r)
    }
    fn on(&self, p: &Point, a: &B, b: &B) -> bool {
        match p {
            None => true,
            Some((x, y)) => {
                self.mul(y, y)
                    == self.add(&self.add(&self.mul(&self.mul(x, x), x), &self.mul(a, x)), b)
            }
        }
    }
    fn plus(&self, p: &Point, q: &Point, a: &B) -> R<Point> {
        let (x, y) = match p {
            None => return Ok(q.clone()),
            Some(p) => p,
        };
        let (u, v) = match q {
            None => return Ok(p.clone()),
            Some(q) => q,
        };
        if x == u && self.add(y, v).is_zero() {
            return Ok(None);
        }
        let m = if x == u {
            self.mul(
                &self.add(&self.mul(&self.n(3), &self.mul(x, x)), a),
                &self.inv(&self.mul(&self.n(2), y))?,
            )
        } else {
            self.mul(&self.sub(v, y), &self.inv(&self.sub(u, x))?)
        };
        let xx = self.sub(&self.sub(&self.mul(&m, &m), x), u);
        let yy = self.sub(&self.mul(&m, &self.sub(x, &xx)), y);
        Ok(Some((xx, yy)))
    }
}
fn bump<K: Ord>(map: &mut BTreeMap<K, i128>, k: K, v: i128) {
    let z = map.entry(k).or_default();
    *z += v;
    map.retain(|_, c| *c != 0);
}
fn twice<K: Ord>(map: &mut BTreeMap<K, i128>) {
    for v in map.values_mut() {
        *v *= 2;
    }
}
fn divexpected(m: u128, ell: u128) -> BTreeMap<u128, i128> {
    let mut r = BTreeMap::new();
    bump(&mut r, 1, m as i128);
    bump(&mut r, m % ell, -1);
    bump(&mut r, 0, -((m - 1) as i128));
    r
}
fn verify(v: &Value) -> R<Value> {
    let p = number(&v["p"])?;
    need(p.bits() == 161, "field bits")?;
    let f = Field { p };
    let ell = number(&v["ell"])?;
    need(ell.bits() == 80, "degree bits")?;
    let l: u128 = v["ell"]
        .as_str()
        .unwrap()
        .parse()
        .map_err(|_| "ell overflow")?;
    let a = number(&v["auxiliary"][0])?;
    let b = number(&v["auxiliary"][1])?;
    let k = Some((number(&v["kernel"][0])?, number(&v["kernel"][1])?));
    for c in [&a, &b, &k.as_ref().unwrap().0, &k.as_ref().unwrap().1] {
        need(c < &f.p, "field range")?;
    }
    need(f.on(&k, &a, &b), "kernel membership")?;
    let rx = k.as_ref().unwrap().0.clone();
    let steps = v["miller_program"].as_array().ok_or("program array")?;
    need(steps.len() == 100, "actual step count")?;
    let mut m = 1u128;
    let mut point = k.clone();
    let mut div = BTreeMap::new();
    let mut norms: BTreeMap<B, i128> = BTreeMap::new();
    let mut negative = false;
    let mut records = Vec::new();
    let mut ratios = 0;
    let mut verticals = 0;
    for (j, step) in steps.iter().enumerate() {
        need(point.is_some(), "premature infinity")?;
        let sq = step["square_before"].as_bool().ok_or("square flag")?;
        let next = m
            .checked_mul(if sq { 2 } else { 1 })
            .and_then(|n| n.checked_add(if sq { 0 } else { 1 }))
            .ok_or("prefix overflow")?;
        need(next <= l, "chain overshoot")?;
        let q = if sq { point.clone() } else { k.clone() };
        let sum = f.plus(&point, &q, &a)?;
        let (xa, ya) = point.as_ref().unwrap();
        let (xb, yb) = q.as_ref().unwrap();
        if sq {
            twice(&mut div);
            twice(&mut norms);
            negative = false;
        }
        bump(&mut div, m % l, 1);
        bump(&mut div, if sq { m % l } else { 1 }, 1);
        bump(&mut div, next % l, -1);
        bump(&mut div, 0, -1);
        let line = &step["line"];
        match line["kind"].as_str() {
            Some("Vertical") => {
                need(
                    sum.is_none() && next == l && j + 1 == steps.len(),
                    "vertical endpoint",
                )?;
                need(
                    number(&line["x"])? == *xa && xa == xb && f.add(ya, yb).is_zero(),
                    "vertical geometry",
                )?;
                bump(&mut norms, xa.clone(), 2);
                verticals += 1;
            }
            Some("Ratio") => {
                let (xc, _) = sum.as_ref().ok_or("ratio sum infinity")?;
                let lam = number(&line["lambda"])?;
                let beta = number(&line["beta"])?;
                let xd = number(&line["denominator_x"])?;
                need(lam < f.p && beta < f.p && xd < f.p, "line field range")?;
                need(
                    f.add(&f.mul(&lam, xa), &beta) == *ya && f.add(&f.mul(&lam, xb), &beta) == *yb,
                    "line incidence",
                )?;
                if point == q {
                    need(
                        f.mul(&f.mul(&f.n(2), ya), &lam)
                            == f.add(&f.mul(&f.n(3), &f.mul(xa, xa)), &a),
                        "tangent derivative",
                    )?;
                }
                need(xd == *xc, "line denominator")?;
                // Coefficients of (lambda*x+beta)^2-F_T(x) = -(x-xa)(x-xb)(x-xc).
                need(
                    f.mul(&lam, &lam) == f.add(&f.add(xa, xb), xc),
                    "norm x2 coefficient",
                )?;
                let pairs = f.add(&f.add(&f.mul(xa, xb), &f.mul(xa, xc)), &f.mul(xb, xc));
                need(
                    f.sub(&f.mul(&f.n(2), &f.mul(&lam, &beta)), &a) == f.sub(&B::zero(), &pairs),
                    "norm x coefficient",
                )?;
                need(
                    f.sub(&f.mul(&beta, &beta), &b) == f.mul(&f.mul(xa, xb), xc),
                    "norm constant coefficient",
                )?;
                bump(&mut norms, xa.clone(), 1);
                bump(&mut norms, xb.clone(), 1);
                bump(&mut norms, xc.clone(), -1);
                negative = !negative;
                ratios += 1;
            }
            _ => return Err("line kind".into()),
        }
        need(div == divexpected(next, l), "weighted divisor identity")?;
        let mut expected = BTreeMap::new();
        bump(&mut expected, rx.clone(), next as i128);
        if let Some((x, _)) = &sum {
            bump(&mut expected, x.clone(), -1);
        }
        need(norms == expected, "weighted norm factor identity")?;
        need(
            negative == ((next - 1) % 2 == 1 || next == l),
            "norm sign identity",
        )?;
        need(div.values().sum::<i128>() == 0, "divisor degree zero")?;
        records.push(json!({"step":j+1,"prefix":next.to_string(),"square_before":sq,"line_kind":line["kind"],"divisor":div.iter().map(|(k,c)|json!([k.to_string(),c.to_string()])).collect::<Vec<_>>(),"norm_factors":norms.iter().map(|(x,c)|json!([x.to_string(),c.to_string()])).collect::<Vec<_>>(),"norm_negative":negative}));
        m = next;
        point = sum;
    }
    need(
        m == l && point.is_none() && div == divexpected(l, l),
        "final exact torsion/divisor",
    )?;
    need(
        ratios == 99 && verticals == 1 && negative,
        "final norm ledger",
    )?;
    Ok(
        json!({"schema":"conductor.actual80-divisor-norm-ledger/v1","steps":steps.len(),"ratio_steps":ratios,"vertical_steps":verticals,"ell":ell.to_string(),"final_divisor":format!("{}[K]-{}[O]",ell,ell),"final_norm":format!("-(X-{})^{}",rx,ell),"rows":records,"primality_independently_checked_here":false,"global_geometry_machine_formalized":false,"certified_End_conductor_target":null,"conventional_target_coefficients":null,"original80bit_goal_complete":false}),
    )
}
fn execute() -> R<()> {
    let args: Vec<_> = env::args().collect();
    need(args.len() == 3, "usage: ledger INPUT OUTPUT")?;
    let bytes = fs::read(&args[1]).map_err(|e| e.to_string())?;
    let v: Value = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    let mut result = verify(&v)?;
    let mut rejections = Vec::new();
    for name in [
        "altered_slope",
        "altered_square",
        "altered_vertical",
        "missing_step",
        "altered_kernel",
    ] {
        let mut bad = v.clone();
        match name {
            "altered_slope" => {
                let z = number(&bad["miller_program"][0]["line"]["lambda"])? + B::one();
                bad["miller_program"][0]["line"]["lambda"] = json!(z.to_string());
            }
            "altered_square" => bad["miller_program"][1]["square_before"] = json!(false),
            "altered_vertical" => {
                let z = number(&bad["miller_program"][99]["line"]["x"])? + B::one();
                bad["miller_program"][99]["line"]["x"] = json!(z.to_string());
            }
            "missing_step" => {
                bad["miller_program"].as_array_mut().unwrap().remove(50);
            }
            "altered_kernel" => {
                let z = number(&bad["kernel"][1])? + B::one();
                bad["kernel"][1] = json!(z.to_string());
            }
            _ => unreachable!(),
        }
        let reason = verify(&bad)
            .err()
            .ok_or_else(|| format!("mutant accepted: {name}"))?;
        rejections.push(json!({"mutation":name,"rejected":true,"reason":reason}));
    }
    result["input_sha256"] = json!(hex::encode(Sha256::digest(&bytes)));
    result["mutations"] = json!(rejections);
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[2])
        .map_err(|e| e.to_string())?;
    serde_json::to_writer_pretty(&mut file, &result).map_err(|e| e.to_string())?;
    println!("PASS actual80:100 weighted divisor/norm ledgers,99 exact cubic norm identities,1 final vertical,5 altered-program/kernel rejects");
    Ok(())
}
fn main() {
    if let Err(e) = execute() {
        eprintln!("FAIL {e}");
        std::process::exit(2)
    }
}
