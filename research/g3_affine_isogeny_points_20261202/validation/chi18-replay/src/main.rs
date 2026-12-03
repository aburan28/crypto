// chi18-replay: independent native replay of the chi_18 value S_L for affine-type
// (2,2,2) codomains of genus-3 hyperelliptic Jacobians y^2 = f(x) over F_p.
// Validator for gate G3.  [pcc:unverified]
//
// Specification read: research/g3_affine_twist_20261121/{fpeval.py,run.py,derive.py,
// formulas/f_001000.json,formulas/f_110111.json,data/main.jsonl,data/summary.json,RESULTS.md}.
// The producer's native code (research/g3_affine_isogeny_points_20261202/native/) was NOT read.
//
// How this program differs from the Python study (fpeval.py) and from a straight port of it:
//   * Field: K = F_p[z]/(f) (deg 7) and ONE quartic extension K4 = K[w]/(g(w)) with g a random
//     monic quartic found by a Rabin-style test (no linear or quadratic factor over K), instead of
//     the two nested quadratic extensions K2 = K[s]/(s^2-n), K4 = K2[w]/(w^2-m).  There is no
//     "non-square" parameter; the randomness is the quartic g, the generator of the 2-Sylow
//     subgroup, the primitive 8th root and the choice of fourth roots.
//   * Fourth roots: not Tonelli-Shanks.  With N = q^4-1 = 2^s Q (q = p^7) a fourth power d of K*
//     is written d = d1^4 * c^(-m) with d1 = d^(1/4 mod Q), c = d^Q in the 2-Sylow subgroup H and
//     m in {1,3}; the discrete log of c in H is read from a table zeta^k (k < 2^s) (Zech/dlog
//     style) and the root is d1 * zeta^(-m k/4).  Every root is checked by r^4 == d in K4.
//   * Exponents of 155 bits are handled by a small hand-written big integer.
//   * The permutation table is decoded from my own enumeration of all 8! permutations in
//     lexicographic order (own next_permutation, own normset).
//   * JSON is read by a hand-written parser; SHA-256 is hand-written.
//
// Usage: chi18-replay REPO_ROOT OUT_JSON

use std::collections::HashMap;
use std::fs;
use std::process::Command;
use std::time::Instant;

// ===================================================================== JSON (own reader)
#[derive(Clone, Debug)]
enum Js {
    Null,
    Bool(bool),
    Int(i64),
    Num(f64),
    Str(String),
    Arr(Vec<Js>),
    Obj(Vec<(String, Js)>),
}

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn ws(&mut self) {
        while self.i < self.s.len() && matches!(self.s[self.i], b' ' | b'\n' | b'\r' | b'\t') {
            self.i += 1;
        }
    }
    fn lit(&mut self, w: &str, v: Js) -> Result<Js, String> {
        if self.s[self.i..].starts_with(w.as_bytes()) {
            self.i += w.len();
            Ok(v)
        } else {
            Err(format!("bad literal at {}", self.i))
        }
    }
    fn string(&mut self) -> Result<String, String> {
        // assumes s[i] == '"'
        self.i += 1;
        let mut out: Vec<u8> = Vec::new();
        loop {
            if self.i >= self.s.len() {
                return Err("unterminated string".into());
            }
            let c = self.s[self.i];
            self.i += 1;
            match c {
                b'"' => break,
                b'\\' => {
                    let e = self.s[self.i];
                    self.i += 1;
                    match e {
                        b'"' => out.push(b'"'),
                        b'\\' => out.push(b'\\'),
                        b'/' => out.push(b'/'),
                        b'n' => out.push(b'\n'),
                        b't' => out.push(b'\t'),
                        b'r' => out.push(b'\r'),
                        b'b' => out.push(8),
                        b'f' => out.push(12),
                        b'u' => {
                            let h = std::str::from_utf8(&self.s[self.i..self.i + 4]).map_err(|e| e.to_string())?;
                            let cp = u32::from_str_radix(h, 16).map_err(|e| e.to_string())?;
                            self.i += 4;
                            let ch = char::from_u32(cp).unwrap_or('?');
                            let mut buf = [0u8; 4];
                            out.extend_from_slice(ch.encode_utf8(&mut buf).as_bytes());
                        }
                        _ => return Err("bad escape".into()),
                    }
                }
                _ => out.push(c),
            }
        }
        String::from_utf8(out).map_err(|e| e.to_string())
    }
    fn value(&mut self) -> Result<Js, String> {
        self.ws();
        if self.i >= self.s.len() {
            return Err("unexpected end".into());
        }
        match self.s[self.i] {
            b'{' => {
                self.i += 1;
                let mut v = Vec::new();
                self.ws();
                if self.s[self.i] == b'}' {
                    self.i += 1;
                    return Ok(Js::Obj(v));
                }
                loop {
                    self.ws();
                    if self.s[self.i] != b'"' {
                        return Err(format!("expected key at {}", self.i));
                    }
                    let k = self.string()?;
                    self.ws();
                    if self.s[self.i] != b':' {
                        return Err("expected ':'".into());
                    }
                    self.i += 1;
                    let x = self.value()?;
                    v.push((k, x));
                    self.ws();
                    match self.s[self.i] {
                        b',' => self.i += 1,
                        b'}' => {
                            self.i += 1;
                            break;
                        }
                        _ => return Err(format!("expected , or }} at {}", self.i)),
                    }
                }
                Ok(Js::Obj(v))
            }
            b'[' => {
                self.i += 1;
                let mut v = Vec::new();
                self.ws();
                if self.s[self.i] == b']' {
                    self.i += 1;
                    return Ok(Js::Arr(v));
                }
                loop {
                    let x = self.value()?;
                    v.push(x);
                    self.ws();
                    match self.s[self.i] {
                        b',' => self.i += 1,
                        b']' => {
                            self.i += 1;
                            break;
                        }
                        _ => return Err(format!("expected , or ] at {}", self.i)),
                    }
                }
                Ok(Js::Arr(v))
            }
            b'"' => Ok(Js::Str(self.string()?)),
            b't' => self.lit("true", Js::Bool(true)),
            b'f' => self.lit("false", Js::Bool(false)),
            b'n' => self.lit("null", Js::Null),
            _ => {
                let st = self.i;
                while self.i < self.s.len() && matches!(self.s[self.i], b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9') {
                    self.i += 1;
                }
                let t = std::str::from_utf8(&self.s[st..self.i]).unwrap();
                if t.is_empty() {
                    return Err(format!("unexpected char {:?} at {}", self.s[self.i] as char, self.i));
                }
                if t.contains(|c| c == '.' || c == 'e' || c == 'E') {
                    t.parse::<f64>().map(Js::Num).map_err(|e| format!("{}: {}", t, e))
                } else {
                    t.parse::<i64>().map(Js::Int).map_err(|e| format!("{}: {}", t, e))
                }
            }
        }
    }
}

fn parse_json(text: &str) -> Js {
    let mut p = Parser { s: text.as_bytes(), i: 0 };
    let v = p.value().expect("json parse");
    p.ws();
    assert!(p.i == p.s.len(), "trailing data after json value");
    v
}

impl Js {
    /// Index by key like Python `d[k]`: a missing key is a hard error (never a silent None).
    fn get(&self, k: &str) -> &Js {
        match self {
            Js::Obj(v) => v
                .iter()
                .find(|(kk, _)| kk == k)
                .map(|(_, x)| x)
                .unwrap_or_else(|| panic!("missing key {:?}", k)),
            _ => panic!("get({:?}) on non-object", k),
        }
    }
    fn has(&self, k: &str) -> bool {
        match self {
            Js::Obj(v) => v.iter().any(|(kk, _)| kk == k),
            _ => false,
        }
    }
    fn arr(&self) -> &Vec<Js> {
        match self {
            Js::Arr(v) => v,
            _ => panic!("not an array: {:?}", self),
        }
    }
    fn int(&self) -> i64 {
        match self {
            Js::Int(i) => *i,
            _ => panic!("not an int: {:?}", self),
        }
    }
    fn num(&self) -> f64 {
        match self {
            Js::Num(x) => *x,
            Js::Int(i) => *i as f64,
            _ => panic!("not a number: {:?}", self),
        }
    }
    fn is_null(&self) -> bool {
        matches!(self, Js::Null)
    }
    fn str_(&self) -> &str {
        match self {
            Js::Str(s) => s,
            _ => panic!("not a string"),
        }
    }
    fn bool_(&self) -> bool {
        match self {
            Js::Bool(b) => *b,
            _ => panic!("not a bool"),
        }
    }
    fn dump(&self, ind: usize, out: &mut String) {
        match self {
            Js::Null => out.push_str("null"),
            Js::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            Js::Int(i) => out.push_str(&i.to_string()),
            Js::Num(x) => {
                if x.is_finite() {
                    out.push_str(&format!("{}", x))
                } else {
                    out.push_str("null")
                }
            }
            Js::Str(s) => {
                out.push('"');
                for ch in s.chars() {
                    match ch {
                        '"' => out.push_str("\\\""),
                        '\\' => out.push_str("\\\\"),
                        '\n' => out.push_str("\\n"),
                        '\t' => out.push_str("\\t"),
                        c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
                        c => out.push(c),
                    }
                }
                out.push('"');
            }
            Js::Arr(v) => {
                let scalar = v.iter().all(|x| !matches!(x, Js::Arr(_) | Js::Obj(_)));
                if scalar {
                    out.push('[');
                    for (i, x) in v.iter().enumerate() {
                        if i > 0 {
                            out.push_str(", ");
                        }
                        x.dump(ind, out);
                    }
                    out.push(']');
                } else {
                    out.push_str("[\n");
                    for (i, x) in v.iter().enumerate() {
                        out.push_str(&" ".repeat(ind + 2));
                        x.dump(ind + 2, out);
                        if i + 1 < v.len() {
                            out.push(',');
                        }
                        out.push('\n');
                    }
                    out.push_str(&" ".repeat(ind));
                    out.push(']');
                }
            }
            Js::Obj(v) => {
                out.push_str("{\n");
                for (i, (k, x)) in v.iter().enumerate() {
                    out.push_str(&" ".repeat(ind + 2));
                    Js::Str(k.clone()).dump(0, out);
                    out.push_str(": ");
                    x.dump(ind + 2, out);
                    if i + 1 < v.len() {
                        out.push(',');
                    }
                    out.push('\n');
                }
                out.push_str(&" ".repeat(ind));
                out.push('}');
            }
        }
    }
}

fn jo(items: Vec<(&str, Js)>) -> Js {
    Js::Obj(items.into_iter().map(|(k, v)| (k.to_string(), v)).collect())
}
fn js(s: &str) -> Js {
    Js::Str(s.to_string())
}
fn ji(i: i64) -> Js {
    Js::Int(i)
}
fn jopt(v: Option<u32>) -> Js {
    match v {
        Some(x) => Js::Int(x as i64),
        None => Js::Null,
    }
}

// ===================================================================== SHA-256 (own)
fn sha256_hex(data: &[u8]) -> String {
    const KK: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01,
        0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc,
        0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147,
        0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116, 0x1e376c08,
        0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
        0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
    ];
    let mut h: [u32; 8] = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19];
    let mut msg = data.to_vec();
    let bitlen = (data.len() as u64) * 8;
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bitlen.to_be_bytes());
    for chunk in msg.chunks(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([chunk[4 * i], chunk[4 * i + 1], chunk[4 * i + 2], chunk[4 * i + 3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch = (v[4] & v[5]) ^ ((!v[4]) & v[6]);
            let t1 = v[7].wrapping_add(s1).wrapping_add(ch).wrapping_add(KK[i]).wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(maj);
            v[7] = v[6];
            v[6] = v[5];
            v[5] = v[4];
            v[4] = v[3].wrapping_add(t1);
            v[3] = v[2];
            v[2] = v[1];
            v[1] = v[0];
            v[0] = t1.wrapping_add(t2);
        }
        for i in 0..8 {
            h[i] = h[i].wrapping_add(v[i]);
        }
    }
    h.iter().map(|x| format!("{:08x}", x)).collect::<String>()
}

// ===================================================================== PRNG
struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Rng {
        Rng(seed)
    }
    fn next(&mut self) -> u64 {
        // SplitMix64
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

// ===================================================================== small big integer
#[derive(Clone)]
struct Big(Vec<u32>);
impl Big {
    fn from_u64(x: u64) -> Big {
        let mut b = Big(vec![x as u32, (x >> 32) as u32]);
        b.trim();
        b
    }
    fn trim(&mut self) {
        while self.0.len() > 1 && *self.0.last().unwrap() == 0 {
            self.0.pop();
        }
    }
    fn mul_small(&mut self, m: u32) {
        let mut carry = 0u64;
        for l in self.0.iter_mut() {
            let v = (*l as u64) * (m as u64) + carry;
            *l = v as u32;
            carry = v >> 32;
        }
        if carry > 0 {
            self.0.push(carry as u32);
        }
    }
    fn add_small(&mut self, a: u32) {
        let mut carry = a as u64;
        for l in self.0.iter_mut() {
            if carry == 0 {
                break;
            }
            let v = *l as u64 + carry;
            *l = v as u32;
            carry = v >> 32;
        }
        if carry > 0 {
            self.0.push(carry as u32);
        }
    }
    fn sub_small(&mut self, a: u32) {
        let mut borrow = a as i64;
        for l in self.0.iter_mut() {
            if borrow == 0 {
                break;
            }
            let v = *l as i64 - borrow;
            if v >= 0 {
                *l = v as u32;
                borrow = 0;
            } else {
                *l = (v + (1i64 << 32)) as u32;
                borrow = 1;
            }
        }
        assert!(borrow == 0, "Big underflow");
        self.trim();
    }
    fn shr(&mut self, n: usize) {
        let limbs = n / 32;
        let bits = n % 32;
        if limbs >= self.0.len() {
            self.0 = vec![0];
            return;
        }
        let mut v: Vec<u32> = self.0[limbs..].to_vec();
        if bits > 0 {
            for i in 0..v.len() {
                let hi = if i + 1 < v.len() { v[i + 1] } else { 0 };
                v[i] = (v[i] >> bits) | (hi << (32 - bits));
            }
        }
        self.0 = v;
        self.trim();
    }
    fn rem_u64(&self, m: u64) -> u64 {
        let mut r: u128 = 0;
        for &l in self.0.iter().rev() {
            r = ((r << 32) | l as u128) % (m as u128);
        }
        r as u64
    }
    fn low(&self) -> u32 {
        self.0[0]
    }
    fn bit_len(&self) -> usize {
        let top = *self.0.last().unwrap();
        if top == 0 {
            return 0;
        }
        (self.0.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
    }
    fn bit(&self, i: usize) -> bool {
        (self.0[i / 32] >> (i % 32)) & 1 == 1
    }
    fn trailing_zeros(&self) -> usize {
        let mut t = 0;
        for &l in &self.0 {
            if l == 0 {
                t += 32;
            } else {
                return t + l.trailing_zeros() as usize;
            }
        }
        t
    }
}

// ===================================================================== K = F_p[z]/(f), deg 7
const D: usize = 7;
type K = [u32; D];
type E = [K; 4];

#[derive(Clone)]
struct KF {
    p: u64,
    negf: [u64; D], // (p - f_j) % p for j < 7 ; f monic of degree 7
    q: u64,         // p^7
}

fn k_is_zero(a: &K) -> bool {
    a.iter().all(|&x| x == 0)
}

impl KF {
    fn new(p: u64, f: &[u32; 8]) -> KF {
        assert!(f[7] == 1, "f must be monic of degree 7");
        assert!(p < 500, "p too large for u64 q = p^7");
        let mut negf = [0u64; D];
        for j in 0..D {
            negf[j] = (p - (f[j] as u64 % p)) % p;
        }
        KF { p, negf, q: p.pow(7) }
    }
    fn zero(&self) -> K {
        [0; D]
    }
    fn one(&self) -> K {
        let mut a = [0; D];
        a[0] = 1;
        a
    }
    fn cst(&self, x: u64) -> K {
        let mut a = [0; D];
        a[0] = (x % self.p) as u32;
        a
    }
    fn add(&self, a: &K, b: &K) -> K {
        let mut r = [0u32; D];
        for i in 0..D {
            let s = a[i] as u64 + b[i] as u64;
            r[i] = (if s >= self.p { s - self.p } else { s }) as u32;
        }
        r
    }
    fn sub(&self, a: &K, b: &K) -> K {
        let mut r = [0u32; D];
        for i in 0..D {
            let s = a[i] as u64 + self.p - b[i] as u64;
            r[i] = (if s >= self.p { s - self.p } else { s }) as u32;
        }
        r
    }
    fn mul(&self, a: &K, b: &K) -> K {
        let mut r = [0u64; 2 * D - 1];
        for i in 0..D {
            if a[i] == 0 {
                continue;
            }
            for j in 0..D {
                r[i + j] += a[i] as u64 * b[j] as u64;
            }
        }
        for k in (D..2 * D - 1).rev() {
            let t = r[k] % self.p;
            if t != 0 {
                for j in 0..D {
                    r[k - D + j] += t * self.negf[j];
                }
            }
        }
        let mut out = [0u32; D];
        for i in 0..D {
            out[i] = (r[i] % self.p) as u32;
        }
        out
    }
    fn pow(&self, a: &K, mut e: u64) -> K {
        let mut r = self.one();
        let mut b = *a;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e >>= 1;
        }
        r
    }
    fn inv(&self, a: &K) -> K {
        assert!(!k_is_zero(a), "inverse of zero");
        self.pow(a, self.q - 2)
    }
    fn rand(&self, rng: &mut Rng) -> K {
        let mut a = [0u32; D];
        for i in 0..D {
            a[i] = rng.below(self.p) as u32;
        }
        a
    }
}

fn powmod(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % m;
        }
        b = b * b % m;
        e >>= 1;
    }
    r
}

/// f monic degree 7 over F_p: irreducible iff no root in F_p and z^(p^7) == z (7 is prime).
fn f_irreducible(p: u64, f: &[u32; 8]) -> bool {
    for a in 0..p {
        let mut v = 0u64;
        for i in (0..8).rev() {
            v = (v * a + f[i] as u64) % p;
        }
        if v == 0 {
            return false;
        }
    }
    let kf = KF::new(p, f);
    let mut z = kf.zero();
    z[1] = 1;
    let mut w = z;
    for _ in 0..7 {
        w = kf.pow(&w, p);
    }
    w == z
}

// ===================================================================== K4 = K[w]/(g), g monic quartic
#[derive(Clone)]
struct F4 {
    kf: KF,
    g: [K; 4], // low coefficients g0..g3 of monic w^4 + g3 w^3 + ... + g0
}

impl F4 {
    fn zero(&self) -> E {
        [self.kf.zero(); 4]
    }
    fn one(&self) -> E {
        let mut e = self.zero();
        e[0] = self.kf.one();
        e
    }
    fn embed(&self, a: &K) -> E {
        let mut e = self.zero();
        e[0] = *a;
        e
    }
    fn add(&self, a: &E, b: &E) -> E {
        let mut r = self.zero();
        for i in 0..4 {
            r[i] = self.kf.add(&a[i], &b[i]);
        }
        r
    }
    fn sub(&self, a: &E, b: &E) -> E {
        let mut r = self.zero();
        for i in 0..4 {
            r[i] = self.kf.sub(&a[i], &b[i]);
        }
        r
    }
    fn mul(&self, a: &E, b: &E) -> E {
        let kf = &self.kf;
        let mut r = [kf.zero(); 7];
        for i in 0..4 {
            if k_is_zero(&a[i]) {
                continue;
            }
            for j in 0..4 {
                if k_is_zero(&b[j]) {
                    continue;
                }
                let pr = kf.mul(&a[i], &b[j]);
                r[i + j] = kf.add(&r[i + j], &pr);
            }
        }
        for k in (4..7).rev() {
            let t = r[k];
            if k_is_zero(&t) {
                continue;
            }
            for j in 0..4 {
                let pr = kf.mul(&t, &self.g[j]);
                r[k - 4 + j] = kf.sub(&r[k - 4 + j], &pr);
            }
        }
        [r[0], r[1], r[2], r[3]]
    }
    fn pow_u64(&self, a: &E, mut e: u64) -> E {
        let mut r = self.one();
        let mut b = *a;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e >>= 1;
        }
        r
    }
    fn pow_big(&self, a: &E, e: &Big) -> E {
        let mut r = self.one();
        let n = e.bit_len();
        for i in (0..n).rev() {
            r = self.mul(&r, &r);
            if e.bit(i) {
                r = self.mul(&r, a);
            }
        }
        r
    }
    fn is_zero(&self, a: &E) -> bool {
        a.iter().all(|k| k_is_zero(k))
    }
    fn rand(&self, rng: &mut Rng) -> E {
        let mut e = self.zero();
        for i in 0..4 {
            e[i] = self.kf.rand(rng);
        }
        e
    }
}

// polynomials over K (low -> high), used only for the quartic irreducibility test
fn ptrim(v: &mut Vec<K>) {
    while let Some(l) = v.last() {
        if k_is_zero(l) {
            v.pop();
        } else {
            break;
        }
    }
}
fn pmod(kf: &KF, a: &Vec<K>, b: &Vec<K>) -> Vec<K> {
    let mut r = a.clone();
    ptrim(&mut r);
    let db = b.len() - 1;
    let linv = kf.inv(&b[db]);
    while r.len() > db {
        let dr = r.len() - 1;
        let coef = kf.mul(&r[dr], &linv);
        for j in 0..=db {
            let pr = kf.mul(&coef, &b[j]);
            r[dr - db + j] = kf.sub(&r[dr - db + j], &pr);
        }
        ptrim(&mut r);
    }
    r
}
fn pgcd(kf: &KF, a: &Vec<K>, b: &Vec<K>) -> Vec<K> {
    let mut a = a.clone();
    let mut b = b.clone();
    ptrim(&mut a);
    ptrim(&mut b);
    while !b.is_empty() {
        let r = pmod(kf, &a, &b);
        a = b;
        b = r;
    }
    a
}

fn quartic_irreducible(f4: &F4) -> bool {
    let kf = &f4.kf;
    let mut x = f4.zero();
    x[1] = kf.one();
    let xq = f4.pow_u64(&x, kf.q);
    let xq2 = f4.pow_u64(&xq, kf.q);
    let xq3 = f4.pow_u64(&xq2, kf.q);
    let xq4 = f4.pow_u64(&xq3, kf.q);
    if xq4 != x {
        return false;
    }
    let mut g: Vec<K> = f4.g.to_vec();
    g.push(kf.one());
    for xqk in [xq, xq2] {
        let h = f4.sub(&xqk, &x);
        let hv: Vec<K> = h.to_vec();
        let gc = pgcd(kf, &g, &hv);
        if gc.len() != 1 {
            return false; // nonconstant common factor => linear or quadratic factor
        }
    }
    true
}

// ===================================================================== tower for one row
struct Tower {
    f4: F4,
    s: usize,
    qm1: u64,
    q_mod: u64,  // Q mod (q-1)
    w4_mod: u64, // (m*Q+1)/4 mod (q-1)
    m: u64,
    zpow: Vec<E>,        // zeta^k, k < 2^s, zeta of order 2^s
    dlog: HashMap<E, u32>, // zeta^k -> k
    ipow: [E; 4],        // i^a, i = zeta^(2^(s-2))
    quartic_trials: u32,
}

impl Tower {
    fn build(p: u64, f: &[u32; 8], rng: &mut Rng) -> Tower {
        let kf = KF::new(p, f);
        // random monic quartic over K that stays irreducible
        let mut trials = 0u32;
        let f4 = loop {
            trials += 1;
            let mut g = [kf.zero(); 4];
            for i in 0..4 {
                g[i] = kf.rand(rng);
            }
            if k_is_zero(&g[0]) {
                continue;
            }
            let cand = F4 { kf: kf.clone(), g };
            if quartic_irreducible(&cand) {
                break cand;
            }
        };
        // N = p^28 - 1 = q^4 - 1 = 2^s Q
        let mut n = Big::from_u64(1);
        for _ in 0..28 {
            n.mul_small(p as u32);
        }
        n.sub_small(1);
        let s = n.trailing_zeros();
        assert!(s >= 3 && s <= 20, "unsupported 2-adic valuation {}", s);
        let mut qq = n.clone();
        qq.shr(s);
        assert!(qq.low() & 1 == 1);
        // sanity: K4 is a field of order q^4: a^N == 1 for a random nonzero a
        let a = loop {
            let a = f4.rand(rng);
            if !f4.is_zero(&a) {
                break a;
            }
        };
        assert!(f4.pow_big(&a, &n) == f4.one(), "Fermat check failed: K4 not a field of order p^28");
        let qm1 = kf.q - 1;
        let m: u64 = if qq.low() & 3 == 1 { 3 } else { 1 };
        let mut t = qq.clone();
        t.mul_small(m as u32);
        t.add_small(1);
        assert!(t.low() & 3 == 0);
        t.shr(2);
        let w4_mod = t.rem_u64(qm1);
        let q_mod = qq.rem_u64(qm1);
        // zeta: generator of the 2-Sylow subgroup H (order 2^s)
        let size = 1usize << s;
        let zt = loop {
            let h = f4.rand(rng);
            if f4.is_zero(&h) {
                continue;
            }
            let z = f4.pow_big(&h, &qq);
            let mut t2 = z;
            for _ in 0..(s - 1) {
                t2 = f4.mul(&t2, &t2);
            }
            if t2 != f4.one() {
                break z;
            }
        };
        let mut zpow: Vec<E> = Vec::with_capacity(size);
        zpow.push(f4.one());
        for k in 1..size {
            let nx = f4.mul(&zpow[k - 1], &zt);
            zpow.push(nx);
        }
        assert!(f4.mul(&zpow[size - 1], &zt) == f4.one());
        let mut dlog = HashMap::new();
        for (k, z) in zpow.iter().enumerate() {
            dlog.insert(*z, k as u32);
        }
        assert!(dlog.len() == size, "zeta does not have order 2^s");
        let iel = zpow[1usize << (s - 2)];
        let mut ipow = [f4.one(); 4];
        for a in 1..4 {
            ipow[a] = f4.mul(&ipow[a - 1], &iel);
        }
        // i^2 = -1
        let minus_one = f4.embed(&kf.sub(&kf.zero(), &kf.one()));
        assert!(ipow[2] == minus_one, "i^2 != -1");
        Tower { f4, s, qm1, q_mod, w4_mod, m, zpow, dlog, ipow, quartic_trials: trials }
    }

    fn zeta8_powers(&self, j: usize) -> [E; 8] {
        // zeta8 = zeta^(j * 2^(s-3)), j odd => primitive 8th root of unity
        assert!(j % 2 == 1 && j < 8);
        let z8 = self.zpow[j << (self.s - 3)];
        let f4 = &self.f4;
        let mut out = [f4.one(); 8];
        for k in 1..8 {
            out[k] = f4.mul(&out[k - 1], &z8);
        }
        // checks: z8^4 = -1, z8^8 = 1
        let minus_one = f4.embed(&f4.kf.sub(&f4.kf.zero(), &f4.kf.one()));
        assert!(out[4] == minus_one, "zeta8^4 != -1");
        assert!(f4.mul(&out[7], &out[1]) == f4.one(), "zeta8^8 != 1");
        out
    }

    /// A fourth root of d in K4, d in K*, by: d = d1^4 * c^(-m), d1 = d^(w4), c = d^Q in H,
    /// log_zeta(c) = k from the table, r = d1 * zeta^(-m k / 4).  Verified r^4 == d.
    fn fourth_root(&self, d: &K) -> E {
        let kf = &self.f4.kf;
        let c = kf.pow(d, self.q_mod);
        let d1 = kf.pow(d, self.w4_mod);
        let k = *self
            .dlog
            .get(&self.f4.embed(&c))
            .expect("d^Q not in the 2-Sylow table: d is not a fourth power or a bug") as u64;
        assert!(k % 4 == 0, "log of d^Q not divisible by 4");
        let size = 1u64 << self.s;
        let ey = (size - ((k / 4) * self.m) % size) % size;
        let r = self.f4.mul(&self.f4.embed(&d1), &self.zpow[ey as usize]);
        let r2 = self.f4.mul(&r, &r);
        let r4 = self.f4.mul(&r2, &r2);
        assert!(r4 == self.f4.embed(d), "fourth root check r^4 == d failed");
        let _ = self.qm1;
        r
    }
}

// ===================================================================== permutations, normset, tables
fn next_perm(v: &mut [u8; 8]) -> bool {
    let n = v.len();
    let mut i = n - 1;
    while i > 0 && v[i - 1] >= v[i] {
        i -= 1;
    }
    if i == 0 {
        return false;
    }
    let mut j = n - 1;
    while v[j] <= v[i - 1] {
        j -= 1;
    }
    v.swap(i - 1, j);
    v[i..].reverse();
    true
}

fn all_perms() -> Vec<[u8; 8]> {
    let mut v: [u8; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
    let mut out = Vec::with_capacity(40320);
    loop {
        out.push(v);
        if !next_perm(&mut v) {
            break;
        }
    }
    out
}

fn mask_list(m: u8) -> Vec<u8> {
    (0..8u8).filter(|i| (m >> i) & 1 == 1).collect()
}

/// normset of the study: smaller of S and its complement by (len, sorted list).
fn norm_mask(m: u8) -> u8 {
    let c = !m;
    let a = mask_list(m);
    let b = mask_list(c);
    if (a.len(), a) <= (b.len(), b) {
        m
    } else {
        c
    }
}

fn key_of(masks: &[u8]) -> Vec<u8> {
    let mut v: Vec<u8> = masks.iter().map(|&m| norm_mask(m)).collect();
    v.sort();
    v.dedup();
    v
}

fn mask_of(list: &[u8]) -> u8 {
    list.iter().fold(0u8, |a, &i| a | (1 << i))
}

fn image_key(sig: &[u8; 8], subs: &[u8]) -> Vec<u8> {
    let imgs: Vec<u8> = subs
        .iter()
        .map(|&m| {
            let mut r = 0u8;
            for i in 0..8 {
                if (m >> i) & 1 == 1 {
                    r |= 1 << sig[i];
                }
            }
            r
        })
        .collect();
    key_of(&imgs)
}

struct Table {
    classes: HashMap<Vec<u8>, Vec<usize>>, // key -> permutation indices in lexicographic order
}
fn build_table(perms: &[[u8; 8]], l_subsets: &[u8]) -> Table {
    let mut classes: HashMap<Vec<u8>, Vec<usize>> = HashMap::new();
    for (idx, sig) in perms.iter().enumerate() {
        classes.entry(image_key(sig, l_subsets)).or_default().push(idx);
    }
    Table { classes }
}

// ===================================================================== formula
struct Formula {
    l_subsets: Vec<u8>,
    pairs: Vec<(usize, usize)>,
    factors: Vec<Vec<(usize, Vec<u8>)>>,
    nterms: usize,
}
fn load_formula(path: &str) -> (Formula, String) {
    let txt = fs::read_to_string(path).expect("read formula");
    let h = sha256_hex(txt.as_bytes());
    let j = parse_json(&txt);
    let l_subsets: Vec<u8> = j
        .get("report")
        .get("L_subsets")
        .arr()
        .iter()
        .map(|s| mask_of(&s.arr().iter().map(|x| x.int() as u8).collect::<Vec<u8>>()))
        .collect();
    let pairs: Vec<(usize, usize)> = j
        .get("pairs")
        .arr()
        .iter()
        .map(|pr| (pr.arr()[0].int() as usize, pr.arr()[1].int() as usize))
        .collect();
    let mut expect = Vec::new();
    for i in 0..8 {
        for k in (i + 1)..8 {
            expect.push((i, k));
        }
    }
    assert!(pairs == expect, "pairs are not the lexicographic i<j list");
    let mut factors = Vec::new();
    let mut nterms = 0;
    for fp in j.get("formula").arr() {
        let mut terms = Vec::new();
        for t in fp.get("terms").arr() {
            let k = t.arr()[0].int();
            assert!((0..8).contains(&k));
            let v: Vec<u8> = t.arr()[1].arr().iter().map(|x| x.int() as u8).collect();
            assert!(v.len() == 28 && v.iter().all(|&e| e <= 2), "exponent outside {{0,1,2}}");
            terms.push((k as usize, v));
            nterms += 1;
        }
        factors.push(terms);
    }
    assert!(factors.len() == 18);
    (Formula { l_subsets, pairs, factors, nterms }, h)
}

fn eval_s(tw: &Tower, fm: &Formula, es: &[K; 8], z8: &[E; 8], rng: &mut Option<Rng>, nroots: &mut u64) -> E {
    let f4 = &tw.f4;
    let kf = &f4.kf;
    let mut rho: Vec<E> = Vec::with_capacity(28);
    for &(i, j) in &fm.pairs {
        let d = kf.sub(&es[j], &es[i]);
        assert!(!k_is_zero(&d), "e_i == e_j");
        let mut r = tw.fourth_root(&d);
        if let Some(rg) = rng.as_mut() {
            let a = rg.below(4) as usize;
            if a > 0 {
                r = f4.mul(&r, &tw.ipow[a]);
            }
        }
        *nroots += 1;
        rho.push(r);
    }
    let sq: Vec<E> = rho.iter().map(|r| f4.mul(r, r)).collect();
    let mut tot = f4.one();
    for factor in &fm.factors {
        let mut acc = f4.zero();
        for (k, v) in factor {
            let mut t = z8[*k];
            for (idx, &e) in v.iter().enumerate() {
                match e {
                    0 => {}
                    1 => t = f4.mul(&t, &rho[idx]),
                    2 => t = f4.mul(&t, &sq[idx]),
                    _ => unreachable!(),
                }
            }
            acc = f4.add(&acc, &t);
        }
        tot = f4.mul(&tot, &acc);
    }
    tot
}

fn in_fp(e: &E) -> Option<u32> {
    for i in 0..4 {
        for j in 0..D {
            if (i, j) != (0, 0) && e[i][j] != 0 {
                return None;
            }
        }
    }
    Some(e[0][0])
}

// ===================================================================== data
struct Ev {
    t: u32,
    c: u32,
    val: Option<u32>,
    formula2: Option<Option<u32>>, // key present?  value (null -> None)
    gates: Option<(bool, bool, bool)>,
}
struct Row {
    p: u32,
    f: [u32; 8],
    l: i64,
    key: Vec<u8>,
    key_normalized_in_file: bool,
    evals: Vec<Ev>,
}

fn load_rows(text: &str) -> Vec<Row> {
    let mut rows = Vec::new();
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let j = parse_json(line);
        assert!(j.get("arm").str_() == "main");
        let p = j.get("p").int() as u32;
        let fv = j.get("f").arr();
        assert!(fv.len() == 8, "f must have 8 coefficients");
        let mut f = [0u32; 8];
        for i in 0..8 {
            f[i] = fv[i].int() as u32;
        }
        let raw: Vec<u8> = j
            .get("L_subsets")
            .arr()
            .iter()
            .map(|s| mask_of(&s.arr().iter().map(|x| x.int() as u8).collect::<Vec<u8>>()))
            .collect();
        let key = key_of(&raw);
        let mut rs = raw.clone();
        rs.sort();
        rs.dedup();
        let key_normalized_in_file = rs == key;
        let mut evals = Vec::new();
        for e in j.get("evals").arr() {
            let val = if e.get("val").is_null() { None } else { Some(e.get("val").int() as u32) };
            let formula2 = if e.has("formula2_val") {
                Some(if e.get("formula2_val").is_null() { None } else { Some(e.get("formula2_val").int() as u32) })
            } else {
                None
            };
            let gates = if e.has("inv_roots") {
                Some((e.get("inv_roots").bool_(), e.get("inv_zeta8").bool_(), e.get("inv_sigma").bool_()))
            } else {
                None
            };
            evals.push(Ev { t: e.get("t").int() as u32, c: e.get("c").int() as u32, val, formula2, gates });
        }
        rows.push(Row { p, f, l: j.get("L").int(), key, key_normalized_in_file, evals });
    }
    rows
}

// ===================================================================== variants
#[derive(Clone, Copy, PartialEq, Debug)]
enum SigmaMode {
    First,
    Last,
    Random,
}
#[derive(Clone, Copy, PartialEq, Debug)]
enum KeyMode {
    Own,
    OtherStable,
    NonStable,
}
#[derive(Clone)]
struct Cfg {
    name: String,
    seed: u64,
    z8_index: usize,
    rand_i: bool,
    sigma: SigmaMode,
    keymode: KeyMode,
    perturb: bool,
    second_formula: bool,
    z8_all: bool, // also evaluate with all four primitive 8th roots in the same tower and count disagreements
}

struct VarResult {
    vals: Vec<Vec<Option<u32>>>,
    nroots: u64,
    secs: f64,
    quartic_trials: u64,
    max_s: usize,
    perturb_shifts: u64,
    sigma_idx_used: Vec<Vec<usize>>,
    z8_disagree: u64,
    z8_extra_evals: u64,
}

struct Ctx<'a> {
    perms: &'a [[u8; 8]],
    fm_a: &'a Formula,
    fm_b: &'a Formula,
    tab_a: &'a Table,
    tab_b: &'a Table,
    stable: &'a Vec<Vec<u8>>, // sorted stable keys
    all_keys_sorted: &'a Vec<Vec<u8>>,
}

fn run_variant(rows: &[Row], cx: &Ctx, cfg: &Cfg) -> VarResult {
    let t0 = Instant::now();
    let (fm, tab) = if cfg.second_formula { (cx.fm_b, cx.tab_b) } else { (cx.fm_a, cx.tab_a) };
    let mut vals = Vec::with_capacity(rows.len());
    let mut sig_used = Vec::with_capacity(rows.len());
    let mut nroots = 0u64;
    let mut trials = 0u64;
    let mut max_s = 0usize;
    let mut shifts = 0u64;
    let mut z8_dis = 0u64;
    let mut z8_extra = 0u64;
    for (ri, row) in rows.iter().enumerate() {
        let p = row.p as u64;
        let mut rng = Rng::new(cfg.seed ^ (ri as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15));
        let mut f = row.f;
        if cfg.perturb {
            loop {
                f[0] = (f[0] + 1) % row.p;
                shifts += 1;
                if f_irreducible(p, &f) {
                    break;
                }
            }
        } else {
            assert!(f_irreducible(p, &f), "recorded f is not irreducible (row {})", ri);
        }
        let tw = Tower::build(p, &f, &mut rng);
        trials += tw.quartic_trials as u64;
        max_s = max_s.max(tw.s);
        let kf = &tw.f4.kf;
        let mut z = kf.zero();
        z[1] = 1;
        let mut roots = vec![z];
        for _ in 0..6 {
            let nx = kf.pow(roots.last().unwrap(), p);
            roots.push(nx);
        }
        assert!(kf.pow(&roots[6], p) == z, "root cycle does not close");
        let z8 = tw.zeta8_powers(cfg.z8_index);
        let z8_all: Vec<[E; 8]> = if cfg.z8_all { [1usize, 3, 5, 7].iter().map(|&j| tw.zeta8_powers(j)).collect() } else { vec![] };
        let key: Vec<u8> = match cfg.keymode {
            KeyMode::Own => row.key.clone(),
            KeyMode::OtherStable => {
                assert!(cx.stable.len() == 2 && cx.stable.contains(&row.key));
                cx.stable.iter().find(|k| **k != row.key).unwrap().clone()
            }
            KeyMode::NonStable => cx.all_keys_sorted.iter().find(|k| !cx.stable.contains(k)).unwrap().clone(),
        };
        let class = tab.classes.get(&key).expect("row key not in table");
        let sig_idx = match cfg.sigma {
            SigmaMode::First => class[0],
            SigmaMode::Last => *class.last().unwrap(),
            SigmaMode::Random => class[rng.below(class.len() as u64) as usize],
        };
        let sig = cx.perms[sig_idx];
        let mut rrng = if cfg.rand_i { Some(Rng::new(rng.next())) } else { None };
        let mut rv = Vec::new();
        for ev in &row.evals {
            let tt = kf.cst(ev.t as u64);
            let mut us: Vec<K> = Vec::with_capacity(8);
            for i in 0..7 {
                us.push(kf.inv(&kf.sub(&roots[i], &tt)));
            }
            us.push(kf.zero());
            let mut es = [kf.zero(); 8];
            for i in 0..8 {
                es[i] = us[sig[i] as usize];
            }
            let v = eval_s(&tw, fm, &es, &z8, &mut rrng, &mut nroots);
            for zz in &z8_all {
                let v2 = eval_s(&tw, fm, &es, zz, &mut rrng, &mut nroots);
                z8_extra += 1;
                if in_fp(&v2) != in_fp(&v) {
                    z8_dis += 1;
                }
            }
            rv.push(in_fp(&v));
        }
        vals.push(rv);
        sig_used.push(vec![sig_idx]);
    }
    VarResult { vals, nroots, secs: t0.elapsed().as_secs_f64(), quartic_trials: trials, max_s, perturb_shifts: shifts, sigma_idx_used: sig_used, z8_disagree: z8_dis, z8_extra_evals: z8_extra }
}

struct Cmp {
    n: u64,
    mismatches: u64,
    not_in_fp: u64,
    coincident_equal: u64,
    first: Vec<Js>,
    per_prime: Vec<(u32, u64, u64)>, // p, n, mismatches
}
fn compare(rows: &[Row], vals: &Vec<Vec<Option<u32>>>, which: &str) -> Cmp {
    let mut c = Cmp { n: 0, mismatches: 0, not_in_fp: 0, coincident_equal: 0, first: vec![], per_prime: vec![] };
    let mut pp: HashMap<u32, (u64, u64)> = HashMap::new();
    for (ri, row) in rows.iter().enumerate() {
        assert!(vals[ri].len() == row.evals.len());
        for (ei, ev) in row.evals.iter().enumerate() {
            let rec: Option<u32> = if which == "formula2" {
                ev.formula2.expect("formula2_val key missing in a row that is compared")
            } else {
                ev.val
            };
            let mine = vals[ri][ei];
            c.n += 1;
            let e = pp.entry(row.p).or_insert((0, 0));
            e.0 += 1;
            if mine.is_none() {
                c.not_in_fp += 1;
            }
            if mine != rec {
                c.mismatches += 1;
                e.1 += 1;
                if c.first.len() < 5 {
                    c.first.push(jo(vec![
                        ("row", ji(ri as i64)),
                        ("p", ji(row.p as i64)),
                        ("L", ji(row.l)),
                        ("eval", ji(ei as i64)),
                        ("t", ji(ev.t as i64)),
                        ("mine", jopt(mine)),
                        ("recorded", jopt(rec)),
                    ]));
                }
            } else {
                c.coincident_equal += 1;
            }
        }
    }
    let mut ps: Vec<u32> = pp.keys().cloned().collect();
    ps.sort();
    for p in ps {
        let (n, m) = pp[&p];
        c.per_prime.push((p, n, m));
    }
    c
}

fn cmp_json(c: &Cmp) -> Js {
    jo(vec![
        ("evaluations_compared", ji(c.n as i64)),
        ("mismatches", ji(c.mismatches as i64)),
        ("equal", ji(c.coincident_equal as i64)),
        ("my_values_not_in_Fp", ji(c.not_in_fp as i64)),
        ("first_mismatches", Js::Arr(c.first.clone())),
        (
            "per_prime",
            Js::Arr(
                c.per_prime
                    .iter()
                    .map(|(p, n, m)| jo(vec![("p", ji(*p as i64)), ("n", ji(*n as i64)), ("mismatches", ji(*m as i64))]))
                    .collect(),
            ),
        ),
    ])
}

fn legendre(x: u64, p: u64) -> i32 {
    let x = x % p;
    if x == 0 {
        0
    } else if powmod(x, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

fn wilson(x: u64, n: u64) -> (f64, f64) {
    let z = 1.96f64;
    let ph = x as f64 / n as f64;
    let nn = n as f64;
    let d = 1.0 + z * z / nn;
    let c = (ph + z * z / (2.0 * nn)) / d;
    let h = z * (ph * (1.0 - ph) / nn + z * z / (4.0 * nn * nn)).sqrt() / d;
    (c - h, c + h)
}
fn r4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

#[derive(Default, Clone)]
struct Counts {
    jac: u64,
    twist: u64,
    deg: u64,
}

/// label per row: +1 Jacobian, -1 twist, 0 degenerate, from first evaluation.
fn labels(rows: &[Row], vals: &Vec<Vec<Option<u32>>>, use_recorded: bool) -> (Vec<i32>, i64) {
    let mut out = Vec::new();
    let mut c_mismatch = 0i64;
    for (ri, row) in rows.iter().enumerate() {
        let p = row.p as u64;
        let ev = &row.evals[0];
        let val = if use_recorded { ev.val } else { vals[ri][0] };
        // recompute c = f(t) from f, t (independent of the recorded c) and compare with recorded
        let mut ft = 0u64;
        for i in (0..8).rev() {
            ft = (ft * ev.t as u64 + row.f[i] as u64) % p;
        }
        if ft != ev.c as u64 {
            c_mismatch += 1;
        }
        let s = match val {
            None => panic!("label for a value not in F_p (row {})", ri),
            Some(0) => 0,
            Some(v) => legendre(p - 1, p) * legendre(ev.c as u64, p) * legendre(v as u64, p),
        };
        out.push(s);
    }
    (out, c_mismatch)
}

fn git(root: &str, args: &[&str]) -> String {
    let mut a = vec!["-C", root];
    a.extend_from_slice(args);
    match Command::new("git").args(&a).output() {
        Ok(o) => String::from_utf8_lossy(&o.stdout).trim().to_string(),
        Err(e) => format!("git failed: {}", e),
    }
}
fn tool_version(cmd: &str) -> String {
    match Command::new(cmd).arg("--version").output() {
        Ok(o) => String::from_utf8_lossy(&o.stdout).trim().to_string(),
        Err(e) => format!("{} failed: {}", cmd, e),
    }
}

struct Check {
    name: String,
    pass: bool,
    detail: String,
}
fn checks_json(cs: &[Check]) -> Js {
    Js::Arr(
        cs.iter()
            .map(|c| jo(vec![("check", js(&c.name)), ("pass", Js::Bool(c.pass)), ("detail", js(&c.detail))]))
            .collect(),
    )
}

fn main() {
    let wall = Instant::now();
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() == 3 || args.len() == 4, "usage: chi18-replay REPO_ROOT OUT_JSON [VALUES_JSONL]");
    let root = args[1].trim_end_matches('/').to_string();
    let out_path = args[2].clone();
    let study = format!("{}/research/g3_affine_twist_20261121", root);

    // ---------------------------------------------------------------- inputs and hashes
    let input_files = [
        "fpeval.py",
        "run.py",
        "derive.py",
        "formulas/f_001000.json",
        "formulas/f_110111.json",
        "data/main.jsonl",
        "data/summary.json",
        "RESULTS.md",
        "data.sha256",
        "frozen.sha256",
    ];
    let mut hashes: Vec<(String, String)> = Vec::new();
    let mut hash_map: HashMap<String, String> = HashMap::new();
    for f in input_files.iter() {
        let b = fs::read(format!("{}/{}", study, f)).unwrap_or_else(|e| panic!("read {}: {}", f, e));
        let h = sha256_hex(&b);
        hash_map.insert(f.to_string(), h.clone());
        hashes.push((format!("research/g3_affine_twist_20261121/{}", f), h));
    }
    let src_text: &[u8] = include_bytes!("main.rs");
    let src_sha = sha256_hex(src_text);
    // SHA-256 self-test against known vectors
    assert!(sha256_hex(b"abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    assert!(sha256_hex(b"") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");

    // hash bindings: every input that is pinned in data.sha256 or frozen.sha256 must match
    let data_sha_txt = fs::read_to_string(format!("{}/data.sha256", study)).unwrap();
    let frozen_sha_txt = fs::read_to_string(format!("{}/frozen.sha256", study)).unwrap();
    let recorded_hash = |txt: &str, name: &str| -> String {
        let mut found = String::new();
        for l in txt.lines() {
            let mut it = l.split_whitespace();
            if let (Some(h), Some(f)) = (it.next(), it.next()) {
                if f == name {
                    found = h.to_string();
                }
            }
        }
        found
    };
    let mut gcheck: Vec<Check> = Vec::new();
    for (file, pinfile, txt) in [
        ("data/main.jsonl", "data.sha256", &data_sha_txt),
        ("data/summary.json", "data.sha256", &data_sha_txt),
        ("fpeval.py", "frozen.sha256", &frozen_sha_txt),
        ("run.py", "frozen.sha256", &frozen_sha_txt),
        ("derive.py", "frozen.sha256", &frozen_sha_txt),
        ("formulas/f_001000.json", "frozen.sha256", &frozen_sha_txt),
        ("formulas/f_110111.json", "frozen.sha256", &frozen_sha_txt),
    ] {
        let rec = recorded_hash(txt, file);
        gcheck.push(Check {
            name: format!("{} sha256 equals the value pinned in {}", file, pinfile),
            pass: !rec.is_empty() && hash_map[file] == rec,
            detail: format!("mine {} pinned {}", hash_map[file], if rec.is_empty() { "(absent)" } else { &rec }),
        });
    }
    // RESULTS.md is pinned in neither file: reported only (see the report text)
    gcheck.push(Check {
        name: "RESULTS.md is not pinned by data.sha256 or frozen.sha256 (informational; hash reported only)".into(),
        pass: recorded_hash(&data_sha_txt, "RESULTS.md").is_empty() && recorded_hash(&frozen_sha_txt, "RESULTS.md").is_empty(),
        detail: format!("sha256 {}", hash_map["RESULTS.md"]),
    });

    // ---------------------------------------------------------------- load
    let main_text = fs::read_to_string(format!("{}/data/main.jsonl", study)).unwrap();
    let rows = load_rows(&main_text);
    let n_rows = rows.len();
    let n_evals: usize = rows.iter().map(|r| r.evals.len()).sum();
    let n_two = rows.iter().filter(|r| r.evals.len() == 2).count();
    gcheck.push(Check {
        name: "row and evaluation counts".into(),
        pass: n_rows == 1600 && n_evals == 1680 && n_two == 80 && rows.iter().all(|r| r.evals.len() == 1 || r.evals.len() == 2),
        detail: format!("rows {} evaluations {} rows_with_2_evals {}", n_rows, n_evals, n_two),
    });
    let nulls = rows.iter().flat_map(|r| r.evals.iter()).filter(|e| e.val.is_none()).count();
    let primes: Vec<u32> = {
        let mut v: Vec<u32> = rows.iter().map(|r| r.p).collect();
        v.sort();
        v.dedup();
        v
    };
    gcheck.push(Check {
        name: "prime set".into(),
        pass: primes == vec![17, 19, 29, 31, 37, 41, 43, 47],
        detail: format!("{:?}", primes),
    });
    gcheck.push(Check {
        name: "rows with 2 evaluations are exactly the rows carrying the G2 gate keys".into(),
        pass: rows.iter().all(|r| (r.evals.len() == 2) == r.evals.iter().all(|e| e.formula2.is_some() && e.gates.is_some()))
            && rows.iter().all(|r| r.evals.len() == 2 || r.evals.iter().all(|e| e.formula2.is_none() && e.gates.is_none())),
        detail: "key presence checked with has(), values read with get()".into(),
    });
    gcheck.push(Check {
        name: "recorded c equals f(t) mod p recomputed from f and t, every evaluation".into(),
        pass: rows.iter().all(|r| {
            r.evals.iter().all(|e| {
                let p = r.p as u64;
                let mut ft = 0u64;
                for i in (0..8).rev() {
                    ft = (ft * e.t as u64 + r.f[i] as u64) % p;
                }
                ft == e.c as u64
            })
        }),
        detail: "all 1680".into(),
    });
    gcheck.push(Check {
        name: "recorded L_subsets are already normalised (each subset contains 0) in every row".into(),
        pass: rows.iter().all(|r| r.key_normalized_in_file),
        detail: "".into(),
    });
    gcheck.push(Check { name: "no recorded val is null".into(), pass: nulls == 0, detail: format!("null count {}", nulls) });

    // ---------------------------------------------------------------- formulas and tables
    let (fm_a, fh_a) = load_formula(&format!("{}/formulas/f_001000.json", study));
    let (fm_b, fh_b) = load_formula(&format!("{}/formulas/f_110111.json", study));
    let perms = all_perms();
    assert!(perms.len() == 40320);
    let tab_a = build_table(&perms, &fm_a.l_subsets);
    let tab_b = build_table(&perms, &fm_b.l_subsets);
    let mut class_sizes: Vec<usize> = tab_a.classes.values().map(|v| v.len()).collect();
    class_sizes.sort();
    let mut keys_a: Vec<Vec<u8>> = tab_a.classes.keys().cloned().collect();
    keys_a.sort();
    let mut keys_b: Vec<Vec<u8>> = tab_b.classes.keys().cloned().collect();
    keys_b.sort();
    // Frobenius on the root labels: z^(p^i) -> z^(p^(i+1)), u_8 fixed
    let frob: [u8; 8] = [1, 2, 3, 4, 5, 6, 0, 7];
    let mut stable: Vec<Vec<u8>> = keys_a.iter().filter(|k| image_key(&frob, k) == **k).cloned().collect();
    stable.sort();
    gcheck.push(Check {
        name: "table decoding: 30 Lagrangian classes of 1344 permutations each; same key set for formula 2".into(),
        pass: tab_a.classes.len() == 30 && class_sizes.iter().all(|&s| s == 1344) && keys_a == keys_b,
        detail: format!("classes {} sizes min {} max {} keys_equal_formula2 {}", tab_a.classes.len(), class_sizes[0], class_sizes[class_sizes.len() - 1], keys_a == keys_b),
    });
    gcheck.push(Check {
        name: "exactly 2 keys stable under the Frobenius permutation [1,2,3,4,5,6,0,7] and every row key is one of them".into(),
        pass: stable.len() == 2 && rows.iter().all(|r| stable.contains(&r.key)),
        detail: format!("stable keys {:?}", stable),
    });
    gcheck.push(Check {
        name: "per curve (p,f): the two rows are L=0 and L=1 with the two distinct stable keys".into(),
        pass: {
            let mut m: HashMap<(u32, [u32; 8]), Vec<(i64, Vec<u8>)>> = HashMap::new();
            for r in &rows {
                m.entry((r.p, r.f)).or_default().push((r.l, r.key.clone()));
            }
            m.len() == 800
                && m.values().all(|v| {
                    v.len() == 2 && v[0].0 != v[1].0 && v[0].1 != v[1].1 && stable.contains(&v[0].1) && stable.contains(&v[1].1)
                })
        },
        detail: "800 curves".into(),
    });
    let ctx = Ctx { perms: &perms, fm_a: &fm_a, fm_b: &fm_b, tab_a: &tab_a, tab_b: &tab_b, stable: &stable, all_keys_sorted: &keys_a };

    // ---------------------------------------------------------------- runs
    let mk = |name: &str, seed: u64, z8: usize, ri: bool, sg: SigmaMode, km: KeyMode, pert: bool, f2: bool| Cfg {
        name: name.to_string(),
        seed,
        z8_index: z8,
        rand_i: ri,
        sigma: sg,
        keymode: km,
        perturb: pert,
        second_formula: f2,
        z8_all: false,
    };
    let main_cfg = mk("main", 1001, 1, false, SigmaMode::First, KeyMode::Own, false, false);
    eprintln!("running main ...");
    let main_res = run_variant(&rows, &ctx, &main_cfg);
    let main_cmp = compare(&rows, &main_res.vals, "val");
    if args.len() == 4 {
        // dump of my own values of the main run, for an independent cross-check script
        let mut d = String::new();
        for (ri, row) in rows.iter().enumerate() {
            for (ei, ev) in row.evals.iter().enumerate() {
                let v = match main_res.vals[ri][ei] {
                    Some(x) => x.to_string(),
                    None => "null".to_string(),
                };
                d.push_str(&format!("{{\"row\": {}, \"eval\": {}, \"p\": {}, \"t\": {}, \"val\": {}}}\n", ri, ei, row.p, ev.t, v));
            }
        }
        fs::write(&args[3], d).expect("write values dump");
    }
    eprintln!("main: {} evals, {} mismatches, {:.1}s", main_cmp.n, main_cmp.mismatches, main_res.secs);

    // A/A runs: different seed (quartic g, zeta generator), different primitive 8th root,
    // different fourth-root choices (random i^a), different sigma in the same class.
    let aa_cfgs = vec![
        mk("AA1_seed2002_zeta8^3_randroots_sigma_last", 2002, 3, true, SigmaMode::Last, KeyMode::Own, false, false),
        mk("AA2_seed3003_zeta8^5_randroots_sigma_random", 3003, 5, true, SigmaMode::Random, KeyMode::Own, false, false),
        mk("AA3_seed4004_zeta8^7_randroots_sigma_first", 4004, 7, true, SigmaMode::First, KeyMode::Own, false, false),
        mk("AA4_seed5005_zeta8^1_randroots_sigma_random", 5005, 1, true, SigmaMode::Random, KeyMode::Own, false, false),
    ];
    let mut aa_out = Vec::new();
    let mut aa_all_identical = true;
    let mut aa_results: Vec<VarResult> = Vec::new();
    for cfg in &aa_cfgs {
        eprintln!("running {} ...", cfg.name);
        let res = run_variant(&rows, &ctx, cfg);
        let cm = compare(&rows, &res.vals, "val");
        let ident_main = res.vals == main_res.vals;
        aa_all_identical &= ident_main && cm.mismatches == 0;
        let distinct_sigma = res.sigma_idx_used.iter().zip(main_res.sigma_idx_used.iter()).filter(|(a, b)| a != b).count();
        aa_out.push(jo(vec![
            ("name", js(&cfg.name)),
            ("seed", ji(cfg.seed as i64)),
            ("zeta8_index_j_(zeta8=zeta^(j*2^(s-3)))", ji(cfg.z8_index as i64)),
            ("random_i_power_on_each_fourth_root", Js::Bool(cfg.rand_i)),
            ("sigma_mode", js(&format!("{:?}", cfg.sigma))),
            ("rows_whose_sigma_differs_from_main_run", ji(distinct_sigma as i64)),
            ("values_identical_to_main_run", Js::Bool(ident_main)),
            ("vs_recorded", cmp_json(&cm)),
            ("fourth_roots_verified_r4_eq_d", ji(res.nroots as i64)),
            ("quartic_trials_total", ji(res.quartic_trials as i64)),
            ("seconds", Js::Num(res.secs)),
        ]));
        aa_results.push(res);
    }

    // A/A5: within ONE tower, every evaluation is repeated with all four primitive 8th roots of
    // unity (zeta8^1,3,5,7) and a fresh random i-power on every fourth root; no disagreement allowed.
    let aa5_cfg = Cfg { z8_all: true, name: "AA5_all_four_primitive_8th_roots_in_the_same_tower".to_string(), ..mk("AA5", 5555, 1, true, SigmaMode::Random, KeyMode::Own, false, false) };
    eprintln!("running {} ...", aa5_cfg.name);
    let aa5_res = run_variant(&rows, &ctx, &aa5_cfg);
    let aa5_cmp = compare(&rows, &aa5_res.vals, "val");
    let aa5_ok = aa5_res.z8_disagree == 0 && aa5_cmp.mismatches == 0 && aa5_res.z8_extra_evals == 4 * 1680 && aa5_res.vals == main_res.vals;
    aa_all_identical &= aa5_ok;
    aa_out.push(jo(vec![
        ("name", js(&aa5_cfg.name)),
        ("seed", ji(aa5_cfg.seed as i64)),
        ("per_evaluation_extra_evaluations_with_zeta8_j_in_1_3_5_7_same_tower", ji(aa5_res.z8_extra_evals as i64)),
        ("disagreements_between_the_four_zeta8_choices", ji(aa5_res.z8_disagree as i64)),
        ("values_identical_to_main_run", Js::Bool(aa5_res.vals == main_res.vals)),
        ("vs_recorded", cmp_json(&aa5_cmp)),
        ("fourth_roots_verified_r4_eq_d", ji(aa5_res.nroots as i64)),
        ("seconds", Js::Num(aa5_res.secs)),
    ]));

    // extra gate: second independently derived affine formula f_110111 vs recorded formula2_val
    let f2_cfg = mk("formula2_seed6006", 6006, 1, true, SigmaMode::First, KeyMode::Own, false, true);
    eprintln!("running formula 2 ...");
    let f2_rows: Vec<usize> = (0..rows.len()).filter(|&i| rows[i].evals.len() == 2).collect();
    let f2_rows_data: Vec<Row> = f2_rows
        .iter()
        .map(|&i| Row {
            p: rows[i].p,
            f: rows[i].f,
            l: rows[i].l,
            key: rows[i].key.clone(),
            key_normalized_in_file: true,
            evals: rows[i]
                .evals
                .iter()
                .map(|e| Ev { t: e.t, c: e.c, val: e.val, formula2: e.formula2, gates: e.gates })
                .collect(),
        })
        .collect();
    let f2_res = run_variant(&f2_rows_data, &ctx, &f2_cfg);
    let f2_cmp_f2 = compare(&f2_rows_data, &f2_res.vals, "formula2");
    let f2_cmp_val = compare(&f2_rows_data, &f2_res.vals, "val");

    // negative controls (all rows, all evaluations)
    let nc1 = mk("NC1_perturb_f0_plus_1_until_irreducible", 7007, 1, true, SigmaMode::First, KeyMode::Own, true, false);
    let nc2 = mk("NC2_other_stable_lagrangian_sigma", 8008, 1, true, SigmaMode::First, KeyMode::OtherStable, false, false);
    let nc3 = mk("NC3_non_stable_lagrangian_sigma", 9009, 1, true, SigmaMode::First, KeyMode::NonStable, false, false);
    let mut nc_out = Vec::new();
    let mut nc_all_fail = true;
    for (cfg, desc) in [
        (&nc1, "one coefficient of f (the constant term) changed in a copy of each row, same t and same Lagrangian key; recorded val compared"),
        (&nc2, "sigma taken from the OTHER Frobenius-stable Lagrangian of the curve (the other codomain); recorded val of this row compared"),
        (&nc3, "sigma taken from a Lagrangian key that is not Frobenius-stable; recorded val compared"),
    ] {
        eprintln!("running {} ...", cfg.name);
        let res = run_variant(&rows, &ctx, cfg);
        let cm = compare(&rows, &res.vals, "val");
        let nulls = res.vals.iter().flatten().filter(|v| v.is_none()).count();
        // label counts are not needed; report how many values coincide by chance
        nc_all_fail &= cm.mismatches > 0;
        nc_out.push(jo(vec![
            ("name", js(&cfg.name)),
            ("description", js(desc)),
            ("evaluations_compared", ji(cm.n as i64)),
            ("mismatches", ji(cm.mismatches as i64)),
            ("equal_by_coincidence", ji(cm.coincident_equal as i64)),
            ("of_which_my_value_not_in_Fp", ji(nulls as i64)),
            ("expected_equal_by_chance_if_values_were_uniform_in_Fp_about", Js::Num(rows.iter().map(|r| r.evals.len() as f64 / r.p as f64).sum::<f64>())),
            ("perturbation_steps_total", ji(res.perturb_shifts as i64)),
            ("first_mismatches", Js::Arr(cm.first.clone())),
            ("seconds", Js::Num(res.secs)),
        ]));
    }

    // ---------------------------------------------------------------- labels and counts
    let (lab_mine, cmis_a) = labels(&rows, &main_res.vals, false);
    let (lab_rec, cmis_b) = labels(&rows, &main_res.vals, true);
    let labels_identical = lab_mine == lab_rec;
    let mut per_p: HashMap<u32, Counts> = HashMap::new();
    let mut tot = Counts::default();
    for (ri, row) in rows.iter().enumerate() {
        let c = per_p.entry(row.p).or_default();
        match lab_mine[ri] {
            1 => {
                c.jac += 1;
                tot.jac += 1
            }
            -1 => {
                c.twist += 1;
                tot.twist += 1
            }
            _ => {
                c.deg += 1;
                tot.deg += 1
            }
        }
    }
    // curve-level: coverage and two-kernel table
    let mut curves: HashMap<(u32, [u32; 8]), [i32; 2]> = HashMap::new();
    for (ri, row) in rows.iter().enumerate() {
        let e = curves.entry((row.p, row.f)).or_insert([9, 9]);
        e[row.l as usize] = lab_mine[ri];
    }
    let mut coverage = 0u64;
    let mut both_twist = 0u64;
    let mut with_deg_curves = 0u64;
    let mut two: HashMap<&str, u64> = HashMap::new();
    for (_, s) in curves.iter() {
        assert!(s[0] != 9 && s[1] != 9);
        if s[0] == 1 || s[1] == 1 {
            coverage += 1;
        }
        if s[0] == -1 && s[1] == -1 {
            both_twist += 1;
        }
        if s[0] == 0 || s[1] == 0 {
            with_deg_curves += 1;
        } else {
            let k = match (s[0], s[1]) {
                (1, 1) => "++",
                (1, -1) => "+-",
                (-1, 1) => "-+",
                _ => "--",
            };
            *two.entry(k).or_insert(0) += 1;
        }
    }

    // ---------------------------------------------------------------- compare with summary.json / RESULTS.md
    let summ_text = fs::read_to_string(format!("{}/data/summary.json", study)).unwrap();
    let summ = parse_json(&summ_text);
    let sm = summ.get("main");
    let mut sc: Vec<Check> = Vec::new();
    for p in &primes {
        let rec = sm.get("per_prime").get(&p.to_string());
        let mine = &per_p[p];
        let (rj, rt, rd) = (rec.get("jac").int() as u64, rec.get("twist").int() as u64, rec.get("degenerate").int() as u64);
        sc.push(Check {
            name: format!("summary.json main.per_prime[{}] jac/twist/degenerate", p),
            pass: (rj, rt, rd) == (mine.jac, mine.twist, mine.deg),
            detail: format!("mine {}/{}/{} recorded {}/{}/{}", mine.jac, mine.twist, mine.deg, rj, rt, rd),
        });
        // ratio and Wilson interval
        let n = mine.jac + mine.twist;
        let r = mine.jac as f64 / n as f64;
        let (lo, hi) = wilson(mine.jac, n);
        let rr = rec.get("r").num();
        let w = rec.get("wilson95").arr();
        sc.push(Check {
            name: format!("summary.json main.per_prime[{}] r and Wilson 95", p),
            pass: (r4(r) - rr).abs() < 1e-9 && (r4(lo) - w[0].num()).abs() < 1e-9 && (r4(hi) - w[1].num()).abs() < 1e-9,
            detail: format!("mine r {:.4} [{:.4},{:.4}] recorded r {} [{},{}]", r, lo, hi, rr, w[0].num(), w[1].num()),
        });
    }
    let sa = sm.get("all");
    sc.push(Check {
        name: "summary.json main.all jac/twist/degenerate/codomains".into(),
        pass: (sa.get("jac").int() as u64, sa.get("twist").int() as u64, sa.get("degenerate").int() as u64, sa.get("codomains").int() as u64)
            == (tot.jac, tot.twist, tot.deg, n_rows as u64),
        detail: format!(
            "mine {}/{}/{}/{} recorded {}/{}/{}/{}",
            tot.jac,
            tot.twist,
            tot.deg,
            n_rows,
            sa.get("jac").int(),
            sa.get("twist").int(),
            sa.get("degenerate").int(),
            sa.get("codomains").int()
        ),
    });
    {
        let n = tot.jac + tot.twist;
        let r = tot.jac as f64 / n as f64;
        let (lo, hi) = wilson(tot.jac, n);
        let w = sa.get("r_wilson95").arr();
        sc.push(Check {
            name: "summary.json main.all r and Wilson 95".into(),
            pass: (r4(r) - sa.get("r").num()).abs() < 1e-9 && (r4(lo) - w[0].num()).abs() < 1e-9 && (r4(hi) - w[1].num()).abs() < 1e-9,
            detail: format!("mine r {:.4} [{:.4},{:.4}] ({}/{}) recorded r {} [{},{}]", r, lo, hi, tot.jac, n, sa.get("r").num(), w[0].num(), w[1].num()),
        });
    }
    let cov = sm.get("coverage_at_least_one_jacobian").arr();
    sc.push(Check {
        name: "summary.json coverage_at_least_one_jacobian (curves with at least one Jacobian codomain)".into(),
        pass: cov[0].int() as u64 == coverage && cov[1].int() as usize == curves.len(),
        detail: format!("mine {}/{} recorded {}/{}", coverage, curves.len(), cov[0].int(), cov[1].int()),
    });
    let tl = sm.get("two_L_table");
    let two_get = |k: &str| *two.get(k).unwrap_or(&0);
    sc.push(Check {
        name: "summary.json two_L_table ++ +- -+ -- and with_degenerate".into(),
        pass: tl.get("++").int() as u64 == two_get("++")
            && tl.get("+-").int() as u64 == two_get("+-")
            && tl.get("-+").int() as u64 == two_get("-+")
            && tl.get("--").int() as u64 == two_get("--")
            && tl.get("with_degenerate").int() as u64 == with_deg_curves,
        detail: format!(
            "mine ++ {} +- {} -+ {} -- {} with_degenerate {} ; recorded ++ {} +- {} -+ {} -- {} with_degenerate {}",
            two_get("++"),
            two_get("+-"),
            two_get("-+"),
            two_get("--"),
            with_deg_curves,
            tl.get("++").int(),
            tl.get("+-").int(),
            tl.get("-+").int(),
            tl.get("--").int(),
            tl.get("with_degenerate").int()
        ),
    });
    sc.push(Check {
        name: "curves with both codomains twisted (RESULTS.md: 174/800)".into(),
        pass: both_twist == 174,
        detail: format!("mine {}", both_twist),
    });
    // RESULTS.md main-arm table
    let res_md = fs::read_to_string(format!("{}/RESULTS.md", study)).unwrap();
    let mut in_main = false;
    let mut md_rows: Vec<(String, u64, u64, u64)> = Vec::new();
    for line in res_md.lines() {
        if line.starts_with("## Main arm") {
            in_main = true;
            continue;
        }
        if in_main && line.starts_with("## ") {
            break;
        }
        if in_main && line.starts_with("| ") {
            let cells: Vec<&str> = line.split('|').map(|c| c.trim()).collect();
            // cells[0] empty, cells[1] prime or 'all'
            if cells.len() >= 5 {
                if let (Ok(a), Ok(b), Ok(c)) = (cells[2].parse::<u64>(), cells[3].parse::<u64>(), cells[4].parse::<u64>()) {
                    md_rows.push((cells[1].to_string(), a, b, c));
                }
            }
        }
    }
    let md_ok = md_rows.len() == 9 && md_rows.iter().all(|(name, a, b, c)| {
        if name == "all" {
            (*a, *b, *c) == (tot.jac, tot.twist, tot.deg)
        } else {
            let p: u32 = name.parse().unwrap();
            let m = &per_p[&p];
            (*a, *b, *c) == (m.jac, m.twist, m.deg)
        }
    });
    sc.push(Check {
        name: "RESULTS.md main-arm table (8 primes + all) equals my counts".into(),
        pass: md_ok,
        detail: format!("parsed rows {:?}", md_rows),
    });
    let sum_ok = per_p.values().map(|c| c.jac).sum::<u64>() == tot.jac
        && per_p.values().map(|c| c.twist).sum::<u64>() == tot.twist
        && per_p.values().map(|c| c.deg).sum::<u64>() == tot.deg
        && tot.jac + tot.twist + tot.deg == n_rows as u64;
    sc.push(Check { name: "per-prime counts sum to the totals and to 1600".into(), pass: sum_ok, detail: format!("{}/{}/{}", tot.jac, tot.twist, tot.deg) });
    sc.push(Check {
        name: "labels from my values equal labels from the recorded vals (row by row)".into(),
        pass: labels_identical,
        detail: format!("recorded c vs f(t) mismatches while labelling: {} / {}", cmis_a, cmis_b),
    });
    sc.push(Check {
        name: "headline: 803 Jacobian / 753 twist / 44 degenerate".into(),
        pass: (tot.jac, tot.twist, tot.deg) == (803, 753, 44),
        detail: format!("mine {}/{}/{}", tot.jac, tot.twist, tot.deg),
    });
    // recorded gate booleans (not recomputed here, only counted)
    let gate_rows: Vec<&Row> = rows.iter().filter(|r| r.evals.len() == 2).collect();
    let g_roots: usize = gate_rows.iter().flat_map(|r| r.evals.iter()).filter(|e| e.gates.unwrap().0).count();
    let g_z8: usize = gate_rows.iter().flat_map(|r| r.evals.iter()).filter(|e| e.gates.unwrap().1).count();
    let g_sig: usize = gate_rows.iter().flat_map(|r| r.evals.iter()).filter(|e| e.gates.unwrap().2).count();

    // ---------------------------------------------------------------- verdict
    let main_ok = main_cmp.n == 1680 && main_cmp.mismatches == 0 && main_cmp.not_in_fp == 0 && main_res.nroots == 28 * 1680;
    let all_gate_ok = gcheck.iter().all(|c| c.pass);
    let all_sc_ok = sc.iter().all(|c| c.pass);
    let f2_ok = f2_cmp_f2.mismatches == 0 && f2_cmp_val.mismatches == 0 && f2_cmp_f2.n == 160;
    let verdict = if main_ok && all_gate_ok && all_sc_ok && aa_all_identical && nc_all_fail && f2_ok {
        "REPRODUCED"
    } else if main_cmp.mismatches > 0 {
        "NOT REPRODUCED"
    } else {
        "CHECK FAILED (see checks)"
    };

    // ---------------------------------------------------------------- JSON
    let by_prime_json = Js::Arr(
        primes
            .iter()
            .map(|p| {
                let m = &per_p[p];
                jo(vec![("p", ji(*p as i64)), ("jac", ji(m.jac as i64)), ("twist", ji(m.twist as i64)), ("degenerate", ji(m.deg as i64))])
            })
            .collect(),
    );
    let git_head = git(&root, &["rev-parse", "HEAD"]);
    let git_branch = git(&root, &["rev-parse", "--abbrev-ref", "HEAD"]);
    let git_last_commit_study = git(&root, &["log", "-1", "--format=%H", "--", "research/g3_affine_twist_20261121"]);
    let git_status_study = git(&root, &["status", "--porcelain", "--", "research/g3_affine_twist_20261121"]);
    let git_tracked = git(&root, &["ls-files", "research/g3_affine_twist_20261121/data/main.jsonl", "research/g3_affine_twist_20261121/formulas/f_001000.json", "research/g3_affine_twist_20261121/formulas/f_110111.json"]);
    let out = jo(vec![
        ("schema", js("chi18_replay/v1")),
        ("standing", js("[pcc:unverified]")),
        ("verdict", js(verdict)),
        (
            "what_was_replayed",
            js("S_L (chi_18 value) of the frozen formula f_001000 over F_p[z]/(f) with a quartic extension, for every evaluation of data/main.jsonl; labels s = chi_p(-1)*chi_p(c)*chi_p(val)"),
        ),
        (
            "binding",
            jo(vec![
                ("repo_head", js(&git_head)),
                ("branch", js(&git_branch)),
                ("last_commit_touching_study_dir", js(&git_last_commit_study)),
                ("git_status_porcelain_of_study_dir_empty", Js::Bool(git_status_study.is_empty())),
                ("git_ls_files_inputs", js(&git_tracked)),
                ("src_main_rs_sha256", js(&src_sha)),
                ("rustc", js(&tool_version("rustc"))),
                ("cargo", js(&tool_version("cargo"))),
                ("input_sha256", Js::Obj(hashes.iter().map(|(k, v)| (k.clone(), js(v))).collect())),
                ("formula_f_001000_sha256_parsed", js(&fh_a)),
                ("formula_f_110111_sha256_parsed", js(&fh_b)),
            ]),
        ),
        (
            "formula",
            jo(vec![
                ("id", js("f_001000")),
                ("factors", ji(fm_a.factors.len() as i64)),
                ("terms", ji(fm_a.nterms as i64)),
                ("L_subsets_bitmasks", Js::Arr(fm_a.l_subsets.iter().map(|&m| ji(m as i64)).collect())),
            ]),
        ),
        (
            "method_differences_from_study_and_python",
            Js::Arr(vec![
                js("K4 = (F_p[z]/(f))[w]/(g) with one random irreducible quartic g (Rabin test over K); the study uses two nested quadratic extensions with a non-square n of F_p and a random non-square m of K2"),
                js("fourth roots by d = d1^4 c^(-m) with d1 = d^(1/4 mod Q), c = d^Q in the 2-Sylow subgroup and a discrete-log table zeta^k (k < 2^s); the study uses two Tonelli-Shanks square roots"),
                js("primitive 8th root zeta8 = zeta^(j 2^(s-3)) taken from the Sylow generator, j in {1,3,5,7} varied across runs; the study fixes one"),
                js("each fourth root optionally multiplied by a random power of i in the A/A, NC and formula-2 runs"),
                js("permutation table decoded from my own lexicographic enumeration of S_8 and my own normset; 30 classes of 1344"),
                js("own JSON reader, own SHA-256, own 155-bit integer exponent code; Rust native, no dependencies"),
            ]),
        ),
        ("data_sanity_checks", checks_json(&gcheck)),
        (
            "table_decoding",
            jo(vec![
                ("classes", ji(tab_a.classes.len() as i64)),
                ("class_size_min", ji(class_sizes[0] as i64)),
                ("class_size_max", ji(class_sizes[class_sizes.len() - 1] as i64)),
                ("frobenius_stable_keys", Js::Arr(stable.iter().map(|k| Js::Arr(k.iter().map(|&m| ji(m as i64)).collect())).collect())),
            ]),
        ),
        (
            "main_run",
            jo(vec![
                ("seed", ji(main_cfg.seed as i64)),
                ("zeta8_index_j", ji(main_cfg.z8_index as i64)),
                ("sigma", js("first permutation in lexicographic order of the class")),
                ("rows", ji(n_rows as i64)),
                ("evaluations_compared", ji(main_cmp.n as i64)),
                ("recorded_vals_null", ji(nulls as i64)),
                ("mismatches", ji(main_cmp.mismatches as i64)),
                ("equal", ji(main_cmp.coincident_equal as i64)),
                ("my_values_not_in_Fp", ji(main_cmp.not_in_fp as i64)),
                ("first_mismatches", Js::Arr(main_cmp.first.clone())),
                ("per_prime", cmp_json(&main_cmp).get("per_prime").clone()),
                ("fourth_roots_verified_r4_eq_d", ji(main_res.nroots as i64)),
                ("quartic_trials_total", ji(main_res.quartic_trials as i64)),
                ("max_2adic_valuation_s_of_p28_minus_1", ji(main_res.max_s as i64)),
                ("seconds", Js::Num(main_res.secs)),
            ]),
        ),
        (
            "labels_first_evaluation_of_each_row",
            jo(vec![
                ("rule", js("s = chi_p(-1)*chi_p(c)*chi_p(val); +1 Jacobian, -1 twist, val = 0 degenerate")),
                ("total", jo(vec![("jacobian", ji(tot.jac as i64)), ("twist", ji(tot.twist as i64)), ("degenerate", ji(tot.deg as i64))])),
                ("per_prime", by_prime_json),
                ("curves", ji(curves.len() as i64)),
                ("curves_with_at_least_one_jacobian", ji(coverage as i64)),
                ("curves_both_twist", ji(both_twist as i64)),
                ("two_kernel_table", jo(vec![("++", ji(two_get("++") as i64)), ("+-", ji(two_get("+-") as i64)), ("-+", ji(two_get("-+") as i64)), ("--", ji(two_get("--") as i64)), ("curves_with_a_degenerate_kernel", ji(with_deg_curves as i64))])),
            ]),
        ),
        ("comparison_with_recorded_summary_and_results_md", checks_json(&sc)),
        (
            "A_A",
            jo(vec![
                ("all_identical_to_main_and_to_recorded", Js::Bool(aa_all_identical)),
                ("runs", Js::Arr(aa_out)),
            ]),
        ),
        (
            "negative_controls",
            jo(vec![("all_fail_as_required", Js::Bool(nc_all_fail)), ("runs", Js::Arr(nc_out))]),
        ),
        (
            "extra_gate_second_affine_formula_f_110111",
            jo(vec![
                ("rows", ji(f2_rows.len() as i64)),
                ("evaluations_compared_with_recorded_formula2_val", ji(f2_cmp_f2.n as i64)),
                ("mismatches_vs_formula2_val", ji(f2_cmp_f2.mismatches as i64)),
                ("mismatches_vs_val_(formula equality)", ji(f2_cmp_val.mismatches as i64)),
                ("first_mismatches", Js::Arr(f2_cmp_f2.first.clone())),
            ]),
        ),
        (
            "recorded_gate_booleans_counted_not_recomputed",
            jo(vec![
                ("gate_evaluations", ji((gate_rows.iter().map(|r| r.evals.len()).sum::<usize>()) as i64)),
                ("inv_roots_true", ji(g_roots as i64)),
                ("inv_zeta8_true", ji(g_z8 as i64)),
                ("inv_sigma_true", ji(g_sig as i64)),
            ]),
        ),
        ("wall_seconds_total", Js::Num(wall.elapsed().as_secs_f64())),
    ]);
    let mut s = String::new();
    out.dump(0, &mut s);
    s.push('\n');
    fs::write(&out_path, s).expect("write output json");
    eprintln!("verdict: {}  wall {:.1}s", verdict, wall.elapsed().as_secs_f64());
    println!("{}", verdict);
}
