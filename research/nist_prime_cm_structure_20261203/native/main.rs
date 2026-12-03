//! nistcm: native checks for research/nist_prime_cm_structure_20261203.
//!
//!   nistcm params <repo-root> <study-dir>
//!       Cross-checks the five NIST prime curves between the pinned std-curves records
//!       (docs/curves/standards/parameters.json) and OpenSSL's explicit-parameter dumps
//!       (outputs/openssl/<name>.txt), verifies the ANSI X9.62 / FIPS 186 seed relation
//!       b^2 c = -27 (mod p), a = -3 and G on E; writes outputs/params.json and gp/params.gp.
//!   nistcm verify <study-dir>
//!       Independent re-verification of the PARI/GP outputs (no PARI, no shared code):
//!       [n]G = O, Hasse, every ECPP certificate, factorization products, f_pi and D_K,
//!       Kronecker table, genus 2-rank and Redei 4-rank, the Galois factor-degree patterns
//!       (predicted here from the companion matrix of x^2 - t x + p), Lenstra invariants
//!       through the {1, pi} recurrence, minimal endomorphism norm, embedding degree.
//!       Writes outputs/independent_verification.json; exit status 1 on any failure.
//!   nistcm tamper <study-dir>
//!       Negative controls for the certificate checker (corrupted fields, broken chain,
//!       strong pseudoprimes). Writes outputs/tamper_tests.json.
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};
use serde_json::{json, Map, Number, Value};
use sha1::{Digest, Sha1};
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

type R<T> = Result<T, String>;

const CURVES: [(&str, &str); 5] = [
    ("P-192", "prime192v1"),
    ("P-224", "secp224r1"),
    ("P-256", "prime256v1"),
    ("P-384", "secp384r1"),
    ("P-521", "secp521r1"),
];

fn bi(s: &str) -> BigInt {
    s.trim().parse().unwrap_or_else(|_| panic!("bad integer {s}"))
}
fn hx(s: &str) -> BigInt {
    BigInt::parse_bytes(s.trim().trim_start_matches("0x").as_bytes(), 16).expect("hex")
}
fn md(a: &BigInt, m: &BigInt) -> BigInt {
    let r = a % m;
    if r.is_negative() {
        r + m
    } else {
        r
    }
}
fn num(v: &Value) -> BigInt {
    match v {
        Value::Number(n) => bi(&n.to_string()),
        Value::String(s) => bi(s),
        _ => panic!("not a number: {v}"),
    }
}
fn jn(x: &BigInt) -> Value {
    Value::Number(x.to_string().parse::<Number>().unwrap())
}
fn big(x: i64) -> BigInt {
    BigInt::from(x)
}

// ------------------------------------------------------------------ arithmetic
fn inv(a: &BigInt, n: &BigInt) -> R<BigInt> {
    let a = md(a, n);
    let e = a.extended_gcd(n);
    if !e.gcd.is_one() {
        return Err("non-invertible denominator".into());
    }
    Ok(md(&e.x, n))
}

type Pt = Option<(BigInt, BigInt)>;

/// Strict affine addition over Z/N: any non-invertible denominator is an error
/// (used for certificates, where N is not yet known to be prime).
fn add_strict(p: &Pt, q: &Pt, a: &BigInt, n: &BigInt) -> R<Pt> {
    match (p, q) {
        (None, _) => Ok(q.clone()),
        (_, None) => Ok(p.clone()),
        (Some((x1, y1)), Some((x2, y2))) => {
            let lam = if x1 == x2 && y1 == y2 {
                md(&((big(3) * x1 * x1 + a) * inv(&(big(2) * y1), n)?), n)
            } else {
                md(&((y2 - y1) * inv(&(x2 - x1), n)?), n)
            };
            let x3 = md(&(&lam * &lam - x1 - x2), n);
            let y3 = md(&(&lam * (x1 - &x3) - y1), n);
            Ok(Some((x3, y3)))
        }
    }
}

fn mul_strict(p: &Pt, k: &BigInt, a: &BigInt, n: &BigInt) -> R<Pt> {
    let mut r: Pt = None;
    for c in k.to_str_radix(2).chars() {
        r = add_strict(&r, &r, a, n)?;
        if c == '1' {
            r = add_strict(&r, p, a, n)?;
        }
    }
    Ok(r)
}

/// Group law over a prime field, where the point at infinity may appear.
fn add_field(p: &Pt, q: &Pt, a: &BigInt, f: &BigInt) -> Pt {
    match (p, q) {
        (None, _) => q.clone(),
        (_, None) => p.clone(),
        (Some((x1, y1)), Some((x2, y2))) => {
            if x1 == x2 && md(&(y1 + y2), f).is_zero() {
                return None;
            }
            add_strict(p, q, a, f).expect("prime field")
        }
    }
}

fn mul_field(p: &Pt, k: &BigInt, a: &BigInt, f: &BigInt) -> Pt {
    let mut r: Pt = None;
    for c in k.to_str_radix(2).chars() {
        r = add_field(&r, &r, a, f);
        if c == '1' {
            r = add_field(&r, p, a, f);
        }
    }
    r
}

/// Deterministic Miller-Rabin, valid for n < 3.3e24 (first twelve prime bases).
fn mr_prime(n: &BigInt) -> bool {
    let bases = [2u32, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    if *n < big(2) {
        return false;
    }
    for b in bases {
        let b = BigInt::from(b);
        if (n % &b).is_zero() {
            return *n == b;
        }
    }
    let one = BigInt::one();
    let nm1 = n - &one;
    let mut d = nm1.clone();
    let mut s = 0;
    while d.is_even() {
        d /= 2;
        s += 1;
    }
    'outer: for b in bases {
        let mut x = BigInt::from(b).modpow(&d, n);
        if x == one || x == nm1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = &x * &x % n;
            if x == nm1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

fn check_ecpp(cert: &Value) -> R<usize> {
    let n0 = num(&cert["N"]);
    let two64 = BigInt::one() << 64;
    let steps = match cert.get("steps") {
        None => {
            return if n0 < two64 && mr_prime(&n0) { Ok(0) } else { Err(format!("small prime check {n0}")) };
        }
        Some(s) => s.as_array().ok_or("steps")?,
    };
    let mut expect = n0;
    for st in steps {
        let (ni, ti, si, ai) = (num(&st[0]), num(&st[1]), num(&st[2]), num(&st[3]));
        let (x, y) = (num(&st[4][0]), num(&st[4][1]));
        if ni != expect {
            return Err("chain link broken".into());
        }
        if !ni.gcd(&big(6)).is_one() {
            return Err("gcd(N,6) != 1".into());
        }
        let m: BigInt = &ni + 1 - &ti;
        if !(&m % &si).is_zero() || si <= BigInt::zero() {
            return Err("s does not divide m".into());
        }
        let q = &m / &si;
        let b = md(&(&y * &y - &x * &x * &x - &ai * &x), &ni);
        let disc = md(&(big(4) * &ai * &ai * &ai + big(27) * &b * &b), &ni);
        if !disc.gcd(&ni).is_one() {
            return Err("singular curve".into());
        }
        let r = q.sqrt();
        let rm1 = &r - 1;
        if !(&rm1 * &rm1 * &rm1 * &rm1 > ni) {
            return Err("q too small".into());
        }
        let p: Pt = Some((x, y));
        let qp = mul_strict(&p, &si, &ai, &ni)?;
        let (qx, qy) = match &qp {
            None => return Err("[s]P = O".into()),
            Some(v) => v.clone(),
        };
        let rq = mul_strict(&qp, &(&q - 1), &ai, &ni)?;
        if rq != Some((qx, md(&(-qy), &ni))) {
            return Err("[q]([s]P) != O".into());
        }
        expect = q;
    }
    if expect < two64 && mr_prime(&expect) {
        Ok(steps.len())
    } else {
        Err("final q not a small prime".into())
    }
}

fn jacobi(a: &BigInt, n: &BigInt) -> i32 {
    assert!(n.is_positive() && n.is_odd());
    let mut a = md(a, n);
    let mut n = n.clone();
    let mut r = 1;
    while !a.is_zero() {
        while a.is_even() {
            a /= 2;
            let m8 = (&n % 8u32).to_u32().unwrap();
            if m8 == 3 || m8 == 5 {
                r = -r;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (&a % 4u32).to_u32() == Some(3) && (&n % 4u32).to_u32() == Some(3) {
            r = -r;
        }
        a = md(&a, &n);
    }
    if n.is_one() {
        r
    } else {
        0
    }
}

fn kronecker_small(d: &BigInt, l: u64) -> i32 {
    if l == 2 {
        let m = md(d, &big(8)).to_u32().unwrap();
        return if m % 2 == 0 { 0 } else if m == 1 || m == 7 { 1 } else { -1 };
    }
    jacobi(d, &BigInt::from(l))
}

fn primes_below(m: u64) -> Vec<u64> {
    let mut s = vec![true; m as usize];
    s[0] = false;
    s[1] = false;
    let mut i = 2;
    while i * i < m as usize {
        if s[i] {
            let mut j = i * i;
            while j < m as usize {
                s[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (0..m).filter(|&i| s[i as usize]).collect()
}

fn orbits(mm: [[u64; 2]; 2], l: u64, lines: bool) -> Vec<u64> {
    let canon = |v: (u64, u64)| -> (u64, u64) {
        if lines {
            if v.0 != 0 {
                let iv = BigInt::from(v.0).modpow(&BigInt::from(l - 2), &BigInt::from(l)).to_u64().unwrap();
                (1, v.1 * iv % l)
            } else {
                (0, 1)
            }
        } else {
            let neg = ((l - v.0) % l, (l - v.1) % l);
            if neg < v {
                neg
            } else {
                v
            }
        }
    };
    let apply = |w: (u64, u64)| ((mm[0][0] * w.0 + mm[0][1] * w.1) % l, (mm[1][0] * w.0 + mm[1][1] * w.1) % l);
    let mut seen = std::collections::HashSet::new();
    let mut sizes = vec![];
    for a in 0..l {
        for b in 0..l {
            if (a, b) == (0, 0) {
                continue;
            }
            let c = canon((a, b));
            if seen.contains(&c) {
                continue;
            }
            let (mut w, mut k) = (c, 0u64);
            loop {
                seen.insert(w);
                k += 1;
                w = canon(apply(w));
                if w == c {
                    break;
                }
            }
            sizes.push(k);
        }
    }
    sizes.sort();
    sizes
}

fn redei_4rank(ps: &[BigInt]) -> usize {
    let t = ps.len();
    let mut rows = vec![vec![0u8; t]; t];
    for i in 0..t {
        for j in 0..t {
            if i != j {
                let qs = if (&ps[j] % 4u32).to_u32() == Some(1) { ps[j].clone() } else { -ps[j].clone() };
                rows[i][j] = (jacobi(&qs, &ps[i]) == -1) as u8;
            }
        }
        rows[i][i] = rows[i].iter().fold(0, |s, x| s ^ x);
    }
    let mut rank = 0;
    for col in 0..t {
        if let Some(piv) = (rank..t).find(|&i| rows[i][col] == 1) {
            rows.swap(rank, piv);
            for i in 0..t {
                if i != rank && rows[i][col] == 1 {
                    let pr = rows[rank].clone();
                    for (x, y) in rows[i].iter_mut().zip(pr) {
                        *x ^= y;
                    }
                }
            }
            rank += 1;
        }
    }
    t - 1 - rank
}

// ------------------------------------------------------------------ params
fn parse_openssl(text: &str) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    let mut cur: Option<String> = None;
    for line in text.lines() {
        if line.starts_with(' ') || line.starts_with('\t') {
            if let Some(k) = &cur {
                let e = out.entry(k.clone()).or_insert_with(String::new);
                e.push_str(&line.trim().replace(':', ""));
            }
        } else if let Some((k, rest)) = line.split_once(':') {
            let k = k.trim().to_string();
            let rest = rest.trim();
            if !rest.is_empty() {
                out.insert(k.clone(), rest.to_string());
            }
            cur = Some(k);
        }
    }
    out
}

fn x962_c(seed: &[u8], p: &BigInt) -> BigInt {
    let t = p.bits() as usize;
    let s = (t - 1) / 160;
    let h = t - 160 * s;
    let hh = BigInt::from_bytes_be(num_bigint::Sign::Plus, &Sha1::digest(seed));
    let c0 = &hh % (BigInt::one() << h);
    let mut w = c0 & !(BigInt::one() << (h - 1)) & ((BigInt::one() << h) - 1);
    let z = BigInt::from_bytes_be(num_bigint::Sign::Plus, seed);
    let g = seed.len() * 8;
    for i in 1..=s {
        let si = (&z + i) % (BigInt::one() << g);
        let (_, mut bytes) = si.to_bytes_be();
        while bytes.len() < g / 8 {
            bytes.insert(0, 0);
        }
        let wi = BigInt::from_bytes_be(num_bigint::Sign::Plus, &Sha1::digest(&bytes));
        w = (w << 160) | wi;
    }
    w
}

fn cmd_params(repo: &Path, study: &Path) -> R<()> {
    let reg: Value = serde_json::from_str(&fs::read_to_string(repo.join("docs/curves/standards/parameters.json")).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let mut out = Map::new();
    let mut gp = String::from("\\\\ Generated by native/nistcm params; do not edit.\n{\nCURVES = [\n");
    let mut ok_all = true;
    for (i, (name, osl)) in CURVES.iter().enumerate() {
        let rec = reg["curves"].as_array().unwrap().iter().find(|c| c["source_id"] == format!("nist/{name}")).ok_or("missing")?;
        let p = hx(rec["field"]["p"].as_str().unwrap());
        let a = hx(rec["params"]["a"]["raw"].as_str().unwrap());
        let b = hx(rec["params"]["b"]["raw"].as_str().unwrap());
        let gx = hx(rec["generator"]["x"]["raw"].as_str().unwrap());
        let gy = hx(rec["generator"]["y"]["raw"].as_str().unwrap());
        let n = hx(rec["order"].as_str().unwrap());
        let h = hx(rec["cofactor"].as_str().unwrap());
        let seed = rec["characteristics"]["seed"].as_str().unwrap().to_lowercase();
        let txt = fs::read_to_string(study.join(format!("outputs/openssl/{osl}.txt"))).map_err(|e| e.to_string())?;
        let o = parse_openssl(&txt);
        let gen = o["Generator (uncompressed)"].clone();
        let half = (gen.len() - 2) / 2;
        let ogx = hx(&gen[2..2 + half]);
        let ogy = hx(&gen[2 + half..]);
        let ocof: BigInt = bi(o["Cofactor"].split_whitespace().next().unwrap());
        let agree = [
            ("p", hx(&o["Prime"]) == p),
            ("a", hx(&o["A"]) == a),
            ("b", hx(&o["B"]) == b),
            ("gx", ogx == gx),
            ("gy", ogy == gy),
            ("n", hx(&o["Order"]) == n),
            ("h", ocof == h),
            ("seed", o["Seed"].to_lowercase() == seed),
        ];
        let differ: Vec<&str> = agree.iter().filter(|(_, ok)| !ok).map(|(k, _)| *k).collect();
        let seed_bytes: Vec<u8> = (0..seed.len()).step_by(2).map(|k| u8::from_str_radix(&seed[k..k + 2], 16).unwrap()).collect();
        let c = x962_c(&seed_bytes, &p);
        let rel = md(&(&b * &b * &c), &p) == md(&big(-27), &p);
        let on = md(&(&gy * &gy - &gx * &gx * &gx - &a * &gx - &b), &p).is_zero();
        let am3 = a == &p - 3;
        let ok = differ.is_empty() && rel && on && am3 && h.is_one();
        ok_all &= ok;
        println!("{name}: sources_agree={} a=-3:{am3} G_on_E:{on} seed b^2c=-27:{rel} -> {}", differ.is_empty(), if ok { "OK" } else { "FAIL" });
        out.insert(
            name.to_string(),
            json!({"name": name, "openssl_name": osl, "sources_agree": differ.is_empty(), "differing_fields": differ,
                   "a_is_minus3": am3, "G_on_curve": on, "seed": seed, "seed_c": jn(&c),
                   "seed_relation_b2c_eq_minus27": rel, "p": jn(&p), "a": jn(&a), "b": jn(&b),
                   "gx": jn(&gx), "gy": jn(&gy), "n": jn(&n), "h": jn(&h)}),
        );
        gp.push_str(&format!(
            "  [\"{name}\", {p}, {a}, {b}, {n}, {gx}, {gy}, \"{seed}\"]{}\n",
            if i + 1 < CURVES.len() { "," } else { "" }
        ));
    }
    gp.push_str("];\n}\n");
    fs::write(study.join("outputs/params.json"), serde_json::to_string_pretty(&Value::Object(out)).unwrap() + "\n").map_err(|e| e.to_string())?;
    fs::write(study.join("gp/params.gp"), gp).map_err(|e| e.to_string())?;
    if ok_all {
        Ok(())
    } else {
        Err("parameter checks failed".into())
    }
}

// ------------------------------------------------------------------ verify
fn read_json(p: &Path) -> R<Value> {
    serde_json::from_str(&fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?).map_err(|e| e.to_string())
}

fn ilist(v: &Value) -> Vec<u64> {
    let mut x: Vec<u64> = v.as_array().unwrap().iter().map(|e| num(e).to_u64().unwrap()).collect();
    x.sort();
    x
}

fn verify_curve(name: &str, par: &Value, s: &Value, certs: &Value, emb: Option<&Value>, ncerts: Option<&Value>) -> R<Value> {
    let mut rep = Map::new();
    let (p, a, b, n) = (num(&par["p"]), num(&par["a"]), num(&par["b"]), num(&par["n"]));
    let g: Pt = Some((num(&par["gx"]), num(&par["gy"])));
    let (gx, gy) = g.clone().unwrap();
    if !md(&(&gy * &gy - &gx * &gx * &gx - &a * &gx - &b), &p).is_zero() {
        return Err("G not on curve".into());
    }
    if mul_field(&g, &n, &a, &p).is_some() {
        return Err("[n]G != O".into());
    }
    let t = &p + 1 - &n;
    if !(&t * &t <= big(4) * &p && &n * &n > big(16) * &p && num(&s["t"]) == t) {
        return Err("trace/Hasse".into());
    }
    rep.insert("order".into(), json!(true));
    // certificates
    let mut steps = 0;
    for (_, c) in certs.as_object().unwrap() {
        steps += check_ecpp(c)?;
    }
    let need: Vec<BigInt> = [p.clone(), n.clone()]
        .into_iter()
        .chain(s["Dpi_factorization"].as_array().unwrap().iter().map(|f| num(&f[0])))
        .chain(s["twist_factorization"].as_array().unwrap().iter().map(|f| num(&f[0])))
        .collect();
    for q in &need {
        let c = certs.get(q.to_string()).ok_or(format!("missing certificate for {q}"))?;
        if num(&c["N"]) != *q {
            return Err("certificate N mismatch".into());
        }
    }
    rep.insert("ecpp_certificates_checked".into(), json!(certs.as_object().unwrap().len()));
    rep.insert("ecpp_steps_total".into(), json!(steps));
    // factorizations
    let dpi = &t * &t - big(4) * &p;
    let fac: Vec<(BigInt, u32)> = s["Dpi_factorization"].as_array().unwrap().iter().map(|f| (num(&f[0]), num(&f[1]).to_u32().unwrap())).collect();
    let prod = fac.iter().fold(BigInt::one(), |acc, (q, e)| acc * q.pow(*e));
    if prod != -dpi.clone() {
        return Err("Dpi product".into());
    }
    let f_pi = fac.iter().fold(BigInt::one(), |acc, (q, e)| acc * q.pow(e / 2));
    let dk = -fac.iter().filter(|(_, e)| e % 2 == 1).fold(BigInt::one(), |acc, (q, _)| acc * q);
    if !(md(&dk, &big(4)) == big(1) && &f_pi * &f_pi * &dk == dpi && num(&s["D_K"]) == dk && num(&s["f_pi"]) == f_pi) {
        return Err("D_K / f_pi".into());
    }
    let twp = s["twist_factorization"].as_array().unwrap().iter().fold(BigInt::one(), |acc, f| acc * num(&f[0]).pow(num(&f[1]).to_u32().unwrap()));
    if twp != &p + 1 + &t {
        return Err("twist product".into());
    }
    rep.insert("factorizations".into(), json!(true));
    // Kronecker table and genus
    let kt = s["kronecker_D_K"].as_array().unwrap();
    let small = primes_below(1000);
    if kt.len() != small.len() {
        return Err("kronecker table length".into());
    }
    for (row, &l) in kt.iter().zip(small.iter()) {
        if num(&row[0]).to_u64() != Some(l) || num(&row[1]).to_i32() != Some(kronecker_small(&dk, l)) {
            return Err(format!("kronecker mismatch at {l}"));
        }
    }
    let ram: Vec<BigInt> = fac.iter().filter(|(_, e)| e % 2 == 1).map(|(q, _)| q.clone()).collect();
    if redei_4rank(&ram) as i64 != s["genus"]["four_rank_redei"].as_i64().unwrap() || (ram.len() - 1) as i64 != s["genus"]["two_rank"].as_i64().unwrap() {
        return Err("genus / Redei".into());
    }
    rep.insert("kronecker_and_genus".into(), json!(true));
    // Galois patterns: independent prediction vs PARI observation
    let f_e = num(&s["f_E"]);
    let idx = &f_pi / &f_e;
    let mut gm = Map::new();
    for e in s["galois_mod_l"].as_array().unwrap() {
        let l = num(&e["l"]).to_u64().unwrap();
        let lb = BigInt::from(l);
        let mm = if (&idx % &lb).is_zero() {
            let lam = if l == 2 { md(&t, &lb) } else { md(&(&t * inv(&big(2), &lb)?), &lb) }.to_u64().unwrap();
            [[lam, 0], [0, lam]]
        } else {
            [[0, md(&-p.clone(), &lb).to_u64().unwrap()], [1, md(&t, &lb).to_u64().unwrap()]]
        };
        let mut ok = orbits(mm, l, true) == ilist(&e["phi_observed"]);
        if !e["psi_observed"].is_null() {
            ok &= orbits(mm, l, false) == ilist(&e["psi_observed"]);
        }
        gm.insert(l.to_string(), json!(ok));
        if !ok {
            return Err(format!("galois pattern l={l}"));
        }
    }
    rep.insert("galois_patterns_independent_prediction".into(), Value::Object(gm));
    // Lenstra invariants: pi^k = A + B pi with pi^2 = t pi - p
    let to_basis = |aa: &BigInt, bb: &BigInt| -> (BigInt, BigInt) {
        if idx.is_one() {
            (aa.clone(), bb.clone())
        } else {
            let x0: BigInt = (&t - &idx) / 2;
            (aa + bb * x0, bb * &idx)
        }
    };
    let (mut aa, mut bb) = (BigInt::one(), BigInt::zero());
    let lg = s["lenstra_g"].as_array().unwrap();
    for (k, gk) in lg.iter().enumerate() {
        let na = -(&p * &bb);
        let nb = &aa + &t * &bb;
        aa = na;
        bb = nb;
        let (x, y) = to_basis(&aa, &bb);
        let xm1: BigInt = x - 1;
        if xm1.gcd(&y) != num(gk) {
            return Err(format!("lenstra k={}", k + 1));
        }
    }
    let (x, y) = to_basis(&BigInt::zero(), &BigInt::one());
    let xp1: BigInt = x + 1;
    if xp1.gcd(&y) != num(&s["twist_g"]) {
        return Err("twist g".into());
    }
    rep.insert("lenstra".into(), json!(true));
    let min_norm = (BigInt::one() + &f_e * &f_e * (-dk.clone())) / 4;
    if min_norm != num(&s["min_norm"]) {
        return Err("min norm".into());
    }
    rep.insert("min_norm".into(), json!(true));
    // embedding degree
    if let (Some(em), Some(nc)) = (emb, ncerts) {
        let fac_n: Vec<(BigInt, u32)> = em["n_minus_1_factors"].as_array().unwrap().iter().map(|f| (num(&f[0]), num(&f[1]).to_u32().unwrap())).collect();
        if fac_n.iter().fold(BigInt::one(), |acc, (q, e)| acc * q.pow(*e)) != &n - 1 {
            return Err("n-1 product".into());
        }
        for (q, _) in &fac_n {
            check_ecpp(nc.get(q.to_string()).ok_or(format!("missing n-1 certificate {q}"))?)?;
        }
        let k = num(&em["k"]);
        if !p.modpow(&k, &n).is_one() {
            return Err("p^k != 1".into());
        }
        let mut kk = k.clone();
        for (q, _) in &fac_n {
            if (&k % q).is_zero() && p.modpow(&(&k / q), &n).is_one() {
                return Err("k not minimal".into());
            }
            while (&kk % q).is_zero() {
                kk /= q;
            }
        }
        if !kk.is_one() {
            return Err("k has a factor outside n-1".into());
        }
        rep.insert("embedding".into(), json!(true));
    }
    let _ = name;
    Ok(Value::Object(rep))
}

fn cmd_verify(study: &Path) -> R<()> {
    let par = read_json(&study.join("outputs/params.json"))?;
    let s = read_json(&study.join("outputs/cm_structure.json"))?;
    let emb = read_json(&study.join("outputs/embedding.json")).ok();
    let mut out = Map::new();
    let mut failures = vec![];
    for (name, _) in CURVES {
        let certs = read_json(&study.join(format!("outputs/certs/{name}.json")))?;
        let ncerts = read_json(&study.join(format!("outputs/certs/{name}-n-minus-1.json"))).ok();
        let r = verify_curve(name, &par[name], &s[name], &certs, emb.as_ref().map(|e| &e[name]), ncerts.as_ref());
        match r {
            Ok(v) => {
                println!("{name}: {v}");
                out.insert(name.into(), v);
            }
            Err(e) => {
                println!("{name}: FAILED {e}");
                failures.push(format!("{name}: {e}"));
                out.insert(name.into(), json!({"FAILED": e}));
            }
        }
    }
    out.insert("_failures".into(), json!(failures));
    out.insert("_tool".into(), json!("native/nistcm verify (Rust, num-bigint; no PARI)"));
    fs::write(study.join("outputs/independent_verification.json"), serde_json::to_string_pretty(&Value::Object(out)).unwrap() + "\n").map_err(|e| e.to_string())?;
    if failures.is_empty() {
        println!("all independent checks passed");
        Ok(())
    } else {
        Err(format!("{} failures", failures.len()))
    }
}

fn cmd_tamper(study: &Path) -> R<()> {
    let certs = read_json(&study.join("outputs/certs/P-521.json"))?;
    let big_cert = certs
        .as_object()
        .unwrap()
        .values()
        .max_by_key(|c| c.get("steps").map(|s| s.as_array().unwrap().len()).unwrap_or(0))
        .unwrap()
        .clone();
    let rejects = |c: &Value| check_ecpp(c).is_err();
    let mut res = Map::new();
    res.insert("untouched_accepted".into(), json!(!rejects(&big_cert)));
    for (field, idx) in [("t", 1usize), ("s", 2), ("a4", 3)] {
        let mut c = big_cert.clone();
        let v = num(&c["steps"][3][idx]) + 2;
        c["steps"][3][idx] = jn(&v);
        res.insert(format!("corrupt_{field}_rejected"), json!(rejects(&c)));
    }
    let mut c = big_cert.clone();
    let v = num(&c["steps"][5][4][0]) + 1;
    c["steps"][5][4][0] = jn(&v);
    res.insert("corrupt_point_rejected".into(), json!(rejects(&c)));
    let mut c = big_cert.clone();
    c["steps"].as_array_mut().unwrap().remove(2);
    res.insert("broken_chain_rejected".into(), json!(rejects(&c)));
    res.insert("strong_pseudoprime_3215031751_rejected".into(), json!(!mr_prime(&big(3215031751))));
    res.insert("strong_pseudoprime_3825123056546413051_rejected".into(), json!(!mr_prime(&bi("3825123056546413051"))));
    res.insert("composite_N_claimed_as_small_prime_rejected".into(), json!(rejects(&json!({"N": 3215031751u64}))));
    let all = res.values().all(|v| v == &json!(true));
    res.insert("passed".into(), json!(all));
    println!("{}", Value::Object(res.clone()));
    fs::write(study.join("outputs/tamper_tests.json"), serde_json::to_string_pretty(&Value::Object(res)).unwrap() + "\n").map_err(|e| e.to_string())?;
    if all {
        Ok(())
    } else {
        Err("tamper tests failed".into())
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let r = match args.get(1).map(|s| s.as_str()) {
        Some("params") => cmd_params(Path::new(&args[2]), Path::new(&args[3])),
        Some("verify") => cmd_verify(Path::new(&args[2])),
        Some("tamper") => cmd_tamper(Path::new(&args[2])),
        _ => Err("usage: nistcm params <repo> <study> | verify <study> | tamper <study>".into()),
    };
    if let Err(e) = r {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
