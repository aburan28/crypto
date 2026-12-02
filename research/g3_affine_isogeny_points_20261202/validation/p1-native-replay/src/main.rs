//! P1 native replay (validator), research/g3_affine_isogeny_points_20261202.
//! Every number this program writes is labelled [pcc:unverified].
//!
//! Exact point counts over F_{47^k} of
//!   C : y^2 = f(x), deg f = 7 (odd model, one point at infinity), and
//!   X : the published plane quartic G(x, y, z) = 0,
//! then the genus-3 Frobenius data (Newton), #J, primality and Weil checks,
//! negative controls on perturbed inputs, and a key-by-key comparison with the
//! producer's data/verify_p47.json.
//!
//! The producer's src/*.py was not read. The method here differs from the one
//! the dispatch describes for the producer:
//!  * F_{p^k} = F_p[t]/(m) with m the lexicographically LAST monic irreducible
//!    of degree k (coefficient tuple (c_{k-1},...,c_0) read as base-p digits,
//!    largest first). A primitive element g is found and every element is held
//!    as its discrete log (Zech-logarithm arithmetic). The exp table is checked
//!    to be a bijection onto F_q^*, which also proves m irreducible.
//!  * C, method A: square-count table sq[v] = #{y : y^2 = v}, built by squaring
//!    every y; N = 1 + sum_x sq[f(x)].
//!  * C, method B: parity of log_g f(x) (a nonzero value is a square iff its
//!    log is even); f(x) is evaluated by packed-digit (SWAR) addition of
//!    exp-table terms, without the Zech table.
//!  * X, method A: projection from [1:0:0] (not on X). Fibres over
//!    [y0:z0] in P^1(F_q); the fibre quartic h(x) = G(x, y0, z0) has
//!    deg gcd(h, x^q - x) distinct F_q-roots.
//!  * X, method B: exhaustive enumeration of every affine (x, y) (outer loop
//!    over x, inner over y) plus the line z = 0 point by point, with
//!    packed-digit addition and no Zech table.
//!
//! No external crates. Integer arithmetic only.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

const P: u32 = 47;
const SELF_SRC: &[u8] = include_bytes!("main.rs");

/// f low -> high, as transcribed from the dispatch; checked against RESULTS.md.
const F_DISPATCH: [u32; 8] = [33, 20, 21, 5, 29, 38, 16, 1];
/// (coefficient, deg x, deg y, deg z), as transcribed from the dispatch; checked against RESULTS.md.
type Mono = (u32, u32, u32, u32);
const X_DISPATCH: [Mono; 15] = [
    (1, 0, 0, 4),
    (32, 0, 1, 3),
    (21, 0, 2, 2),
    (10, 0, 3, 1),
    (8, 0, 4, 0),
    (42, 1, 0, 3),
    (24, 1, 1, 2),
    (22, 1, 2, 1),
    (25, 1, 3, 0),
    (6, 2, 0, 2),
    (14, 2, 1, 1),
    (5, 2, 2, 0),
    (31, 3, 0, 1),
    (41, 3, 1, 0),
    (42, 4, 0, 0),
];
const CLAIM_N: [u64; 3] = [41, 2267, 103469];
const CLAIM_LKEY: [i128; 3] = [-7, 53, -375];
const CLAIM_J: i128 = 90523;
const SELFTEST_PAIRS: u32 = 20000;
const SELFTEST_SEED_BASE: u64 = 20261202;

// ---------------------------------------------------------------- SHA-256

fn sha256(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let mut msg = data.to_vec();
    let bitlen = (data.len() as u64).wrapping_mul(8);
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
        let (mut a, mut b, mut c, mut d) = (h[0], h[1], h[2], h[3]);
        let (mut e, mut f, mut g, mut hh) = (h[4], h[5], h[6], h[7]);
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = hh.wrapping_add(s1).wrapping_add(ch).wrapping_add(K[i]).wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        for (x, y) in h.iter_mut().zip([a, b, c, d, e, f, g, hh]) {
            *x = x.wrapping_add(y);
        }
    }
    h.iter().map(|x| format!("{x:08x}")).collect()
}

// ---------------------------------------------------------------- JSON (read and write)

#[derive(Clone, Debug)]
enum J {
    Null,
    Bool(bool),
    Num(String),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    /// Strict key access: a missing key is a hard error (never a silent None == None).
    fn key(&self, k: &str) -> &J {
        match self {
            J::Obj(v) => match v.iter().find(|(kk, _)| kk == k) {
                Some((_, x)) => x,
                None => panic!("required key {k:?} missing from producer record"),
            },
            o => panic!("reading key {k:?} from a non-object {o:?}"),
        }
    }
    fn int(&self) -> i128 {
        match self {
            J::Num(s) => s.parse::<i128>().unwrap_or_else(|_| panic!("not an integer: {s}")),
            o => panic!("expected an integer, got {o:?}"),
        }
    }
    fn boolean(&self) -> bool {
        match self {
            J::Bool(b) => *b,
            o => panic!("expected a bool, got {o:?}"),
        }
    }
    fn ints(&self) -> Vec<i128> {
        match self {
            J::Arr(v) => v.iter().map(|x| x.int()).collect(),
            o => panic!("expected an array, got {o:?}"),
        }
    }
    fn entries(&self) -> &Vec<(String, J)> {
        match self {
            J::Obj(v) => v,
            o => panic!("expected an object, got {o:?}"),
        }
    }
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
    fn peek(&self) -> u8 {
        *self.s.get(self.i).unwrap_or_else(|| panic!("unexpected end of JSON"))
    }
    fn lit(&mut self, w: &str, v: J) -> J {
        assert!(self.s[self.i..].starts_with(w.as_bytes()), "bad JSON literal at byte {}", self.i);
        self.i += w.len();
        v
    }
    fn value(&mut self) -> J {
        self.ws();
        match self.peek() {
            b'{' => {
                self.i += 1;
                let mut v = Vec::new();
                self.ws();
                if self.peek() == b'}' {
                    self.i += 1;
                    return J::Obj(v);
                }
                loop {
                    self.ws();
                    let k = match self.value() {
                        J::Str(s) => s,
                        o => panic!("object key is not a string: {o:?}"),
                    };
                    self.ws();
                    assert_eq!(self.peek(), b':', "expected ':' at byte {}", self.i);
                    self.i += 1;
                    let x = self.value();
                    assert!(!v.iter().any(|(kk, _): &(String, J)| *kk == k), "duplicate key {k:?}");
                    v.push((k, x));
                    self.ws();
                    match self.peek() {
                        b',' => self.i += 1,
                        b'}' => {
                            self.i += 1;
                            break;
                        }
                        c => panic!("expected ',' or '}}', got {:?}", c as char),
                    }
                }
                J::Obj(v)
            }
            b'[' => {
                self.i += 1;
                let mut v = Vec::new();
                self.ws();
                if self.peek() == b']' {
                    self.i += 1;
                    return J::Arr(v);
                }
                loop {
                    v.push(self.value());
                    self.ws();
                    match self.peek() {
                        b',' => self.i += 1,
                        b']' => {
                            self.i += 1;
                            break;
                        }
                        c => panic!("expected ',' or ']', got {:?}", c as char),
                    }
                }
                J::Arr(v)
            }
            b'"' => {
                self.i += 1;
                let mut out: Vec<u8> = Vec::new();
                loop {
                    let c = self.peek();
                    self.i += 1;
                    match c {
                        b'"' => break,
                        b'\\' => {
                            let e = self.peek();
                            self.i += 1;
                            match e {
                                b'"' => out.push(b'"'),
                                b'\\' => out.push(b'\\'),
                                b'/' => out.push(b'/'),
                                b'b' => out.push(8),
                                b'f' => out.push(12),
                                b'n' => out.push(b'\n'),
                                b'r' => out.push(b'\r'),
                                b't' => out.push(b'\t'),
                                b'u' => {
                                    let hx = std::str::from_utf8(&self.s[self.i..self.i + 4]).unwrap();
                                    self.i += 4;
                                    let cp = u32::from_str_radix(hx, 16).unwrap();
                                    let ch = char::from_u32(cp).unwrap_or('\u{fffd}');
                                    let mut buf = [0u8; 4];
                                    out.extend_from_slice(ch.encode_utf8(&mut buf).as_bytes());
                                }
                                o => panic!("bad JSON escape {:?}", o as char),
                            }
                        }
                        _ => out.push(c),
                    }
                }
                J::Str(String::from_utf8(out).expect("JSON string is not UTF-8"))
            }
            b't' => self.lit("true", J::Bool(true)),
            b'f' => self.lit("false", J::Bool(false)),
            b'n' => self.lit("null", J::Null),
            _ => {
                let st = self.i;
                while self.i < self.s.len()
                    && matches!(self.s[self.i], b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9')
                {
                    self.i += 1;
                }
                assert!(self.i > st, "bad JSON at byte {st}");
                J::Num(String::from_utf8(self.s[st..self.i].to_vec()).unwrap())
            }
        }
    }
}

fn parse_json(s: &str) -> J {
    let mut p = Parser { s: s.as_bytes(), i: 0 };
    let v = p.value();
    p.ws();
    assert_eq!(p.i, p.s.len(), "trailing data after JSON value");
    v
}

fn esc(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\r' => o.push_str("\\r"),
            '\t' => o.push_str("\\t"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn ser(v: &J, ind: usize, out: &mut String) {
    let pad = |n: usize| " ".repeat(n);
    match v {
        J::Null => out.push_str("null"),
        J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
        J::Num(s) => out.push_str(s),
        J::Str(s) => out.push_str(&esc(s)),
        J::Arr(a) => {
            if a.is_empty() {
                out.push_str("[]");
            } else if a.iter().all(|x| matches!(x, J::Num(_) | J::Bool(_) | J::Null)) {
                out.push('[');
                for (i, x) in a.iter().enumerate() {
                    if i > 0 {
                        out.push_str(", ");
                    }
                    ser(x, ind, out);
                }
                out.push(']');
            } else {
                out.push_str("[\n");
                for (i, x) in a.iter().enumerate() {
                    out.push_str(&pad(ind + 2));
                    ser(x, ind + 2, out);
                    if i + 1 < a.len() {
                        out.push(',');
                    }
                    out.push('\n');
                }
                out.push_str(&pad(ind));
                out.push(']');
            }
        }
        J::Obj(o) => {
            if o.is_empty() {
                out.push_str("{}");
                return;
            }
            out.push_str("{\n");
            for (i, (k, x)) in o.iter().enumerate() {
                out.push_str(&pad(ind + 2));
                out.push_str(&esc(k));
                out.push_str(": ");
                ser(x, ind + 2, out);
                if i + 1 < o.len() {
                    out.push(',');
                }
                out.push('\n');
            }
            out.push_str(&pad(ind));
            out.push('}');
        }
    }
}

fn num<T: std::fmt::Display>(x: T) -> J {
    J::Num(x.to_string())
}
fn st(s: &str) -> J {
    J::Str(s.to_string())
}
fn jb(b: bool) -> J {
    J::Bool(b)
}
fn arr<T: std::fmt::Display>(v: &[T]) -> J {
    J::Arr(v.iter().map(num).collect())
}
fn obj(v: Vec<(&str, J)>) -> J {
    J::Obj(v.into_iter().map(|(k, x)| (k.to_string(), x)).collect())
}
fn secs(t: f64) -> J {
    J::Num(format!("{t:.3}"))
}
fn kmap(v: &[u64]) -> J {
    J::Obj(v.iter().enumerate().map(|(i, x)| ((i + 1).to_string(), num(x))).collect())
}

// ---------------------------------------------------------------- F_p polynomials (field construction only)

fn decode(idx: u32, k: usize) -> [u32; 4] {
    let mut d = [0u32; 4];
    let mut v = idx;
    for di in d.iter_mut().take(k) {
        *di = v % P;
        v /= P;
    }
    d
}

fn encode(d: &[u32; 4], k: usize) -> u32 {
    let mut v = 0u32;
    for i in (0..k).rev() {
        v = v * P + d[i];
    }
    v
}

fn pack(d: &[u32; 4], k: usize) -> u32 {
    let mut v = 0u32;
    for (i, di) in d.iter().enumerate().take(k) {
        v |= di << (8 * i);
    }
    v
}

fn unpack_idx(pk: u32, k: usize) -> u32 {
    let mut v = 0u32;
    for i in (0..k).rev() {
        v = v * P + ((pk >> (8 * i)) & 0xff);
    }
    v
}

/// Byte-wise addition mod P of packed digit vectors (each byte in [0, P)).
#[inline(always)]
fn padd(a: u32, b: u32) -> u32 {
    let s = a + b; // bytes <= 2P-2 = 92, no carry between bytes
    let t = s + (128 - P) * 0x0101_0101; // byte >= 128 iff byte of s >= P; max 92+81 = 173
    let m = (t >> 7) & 0x0101_0101;
    s - m * P
}

/// a*b in F_p[t]/(m), m monic of degree k given by its low coefficients c_0..c_{k-1}.
fn fp_mulmod(a: &[u32; 4], b: &[u32; 4], m: &[u32; 4], k: usize) -> [u32; 4] {
    let pp = P as u64;
    let mut pr = [0u64; 7];
    for i in 0..k {
        for j in 0..k {
            pr[i + j] += a[i] as u64 * b[j] as u64;
        }
    }
    for top in (k..2 * k - 1).rev() {
        let c = pr[top] % pp;
        pr[top] = 0;
        if c == 0 {
            continue;
        }
        for j in 0..k {
            // t^top = t^(top-k) * t^k and t^k = -sum m_j t^j
            pr[top - k + j] += ((pp - m[j] as u64) % pp) * c;
        }
    }
    let mut out = [0u32; 4];
    for i in 0..k {
        out[i] = (pr[i] % pp) as u32;
    }
    out
}

fn fp_pow(a: &[u32; 4], mut e: u64, m: &[u32; 4], k: usize) -> [u32; 4] {
    let mut r = [0u32; 4];
    r[0] = 1;
    let mut b = *a;
    while e > 0 {
        if e & 1 == 1 {
            r = fp_mulmod(&r, &b, m, k);
        }
        b = fp_mulmod(&b, &b, m, k);
        e >>= 1;
    }
    r
}

fn is_one(d: &[u32; 4], k: usize) -> bool {
    d[0] == 1 && d[1..k].iter().all(|&x| x == 0)
}

fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut f = Vec::new();
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            f.push(d);
            while n % d == 0 {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        f.push(n);
    }
    f
}

fn fp_inv(a: u32) -> u32 {
    let mut r = 1u64;
    let mut b = (a % P) as u64;
    let mut e = P - 2;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % P as u64;
        }
        b = b * b % P as u64;
        e >>= 1;
    }
    r as u32
}

fn fp_trim(a: &mut Vec<u32>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

/// a mod b over F_p, coefficient vectors low -> high.
fn fp_rem(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut b = b.to_vec();
    fp_trim(&mut b);
    assert!(!b.is_empty(), "division by the zero polynomial");
    let mut r: Vec<u32> = a.iter().map(|x| x % P).collect();
    fp_trim(&mut r);
    let il = fp_inv(*b.last().unwrap()) as u64;
    while r.len() >= b.len() {
        let c = (*r.last().unwrap() as u64 * il) % P as u64;
        let sh = r.len() - b.len();
        for j in 0..b.len() {
            let sub = (c * b[j] as u64 % P as u64) as u32;
            r[sh + j] = (r[sh + j] + P - sub) % P;
        }
        assert_eq!(*r.last().unwrap(), 0);
        fp_trim(&mut r);
    }
    r
}

fn fp_gcd_deg(a: &[u32], b: &[u32]) -> i64 {
    let mut a: Vec<u32> = a.iter().map(|x| x % P).collect();
    let mut b: Vec<u32> = b.iter().map(|x| x % P).collect();
    fp_trim(&mut a);
    fp_trim(&mut b);
    while !b.is_empty() {
        let r = fp_rem(&a, &b);
        a = b;
        b = r;
    }
    a.len() as i64 - 1
}

fn fp_squarefree(f: &[u32]) -> bool {
    let df: Vec<u32> = (1..f.len()).map(|i| (i as u32 % P) * (f[i] % P) % P).collect();
    fp_gcd_deg(f, &df) == 0
}

/// Brute-force irreducibility for monic m of degree k <= 4 (low coefficients c_0..c_{k-1}).
fn fp_irreducible(m: &[u32; 4], k: usize) -> bool {
    let mut full: Vec<u32> = m[..k].to_vec();
    full.push(1);
    if k == 1 {
        return true;
    }
    // no root in F_p
    for r in 0..P as u64 {
        let mut v = 0u64;
        for &c in full.iter().rev() {
            v = (v * r + c as u64) % P as u64;
        }
        if v == 0 {
            return false;
        }
    }
    if k == 4 {
        // no monic quadratic factor
        for b in 0..P {
            for c in 0..P {
                if fp_rem(&full, &[c, b, 1]).is_empty() {
                    return false;
                }
            }
        }
    }
    true
}

// ---------------------------------------------------------------- F_{p^k} in Zech-log form

struct Field {
    k: usize,
    q: u32,
    n: u32, // q - 1; also the encoding of 0 ("ZERO")
    half: u32,
    modulus: [u32; 4],
    gen: [u32; 4],
    exp: Vec<u32>,    // log -> index (digits base p)
    log: Vec<u32>,    // index -> log (n for index 0)
    zech: Vec<u32>,   // d -> log(1 + g^d), n if 1 + g^d = 0
    packed: Vec<u32>, // log -> packed digits; packed[n] = 0
    irreducible_bruteforce: bool,
    exp_bijective: bool,
    selftest_ok: bool,
    build_s: f64,
}

impl Field {
    fn new(k: usize) -> Field {
        let t0 = Instant::now();
        let q = P.pow(k as u32);
        let n = q - 1;
        // modulus: lexicographically last monic irreducible of degree k
        let mut modulus = [0u32; 4];
        let mut irreducible_bruteforce = true;
        if k >= 2 {
            let mut found = false;
            for idx in (0..q).rev() {
                let c = decode(idx, k);
                if fp_irreducible(&c, k) {
                    modulus = c;
                    found = true;
                    break;
                }
            }
            assert!(found, "no irreducible of degree {k}");
            irreducible_bruteforce = fp_irreducible(&modulus, k);
        }
        // primitive element: first index >= 2 whose order is n
        let primes = prime_factors(n as u64);
        let mut gen = [0u32; 4];
        let mut found = false;
        for idx in 2..q {
            let g = decode(idx, k);
            if primes.iter().all(|&r| !is_one(&fp_pow(&g, n as u64 / r, &modulus, k), k)) {
                gen = g;
                found = true;
                break;
            }
        }
        assert!(found, "no primitive element found for k = {k}");
        // exp / log tables, with a bijection check onto F_q^*
        let mut exp = vec![0u32; n as usize];
        let mut log = vec![u32::MAX; q as usize];
        let mut cur = [0u32; 4];
        cur[0] = 1;
        let mut exp_bijective = true;
        for i in 0..n {
            let idx = encode(&cur, k);
            if idx == 0 || log[idx as usize] != u32::MAX {
                exp_bijective = false;
            }
            log[idx as usize] = i;
            exp[i as usize] = idx;
            cur = fp_mulmod(&cur, &gen, &modulus, k);
        }
        if !is_one(&cur, k) {
            exp_bijective = false;
        }
        if log[0] != u32::MAX {
            exp_bijective = false;
        }
        log[0] = n;
        if log.iter().any(|&x| x == u32::MAX) {
            exp_bijective = false;
        }
        assert!(exp_bijective, "exp table is not a bijection onto F_q^* (k = {k})");
        let mut zech = vec![0u32; n as usize];
        for d in 0..n {
            let mut dg = decode(exp[d as usize], k);
            dg[0] = (dg[0] + 1) % P;
            zech[d as usize] = log[encode(&dg, k) as usize];
        }
        let mut packed = vec![0u32; n as usize + 1];
        for i in 0..n {
            packed[i as usize] = pack(&decode(exp[i as usize], k), k);
        }
        packed[n as usize] = 0;
        let mut f = Field {
            k,
            q,
            n,
            half: n / 2,
            modulus,
            gen,
            exp,
            log,
            zech,
            packed,
            irreducible_bruteforce,
            exp_bijective,
            selftest_ok: false,
            build_s: 0.0,
        };
        f.selftest_ok = f.selftest(SELFTEST_PAIRS, SELFTEST_SEED_BASE + k as u64);
        assert!(f.selftest_ok, "field self-test failed for k = {k}");
        f.build_s = t0.elapsed().as_secs_f64();
        f
    }

    #[inline(always)]
    fn mul(&self, a: u32, b: u32) -> u32 {
        let n = self.n;
        if a == n || b == n {
            return n;
        }
        let s = a + b;
        if s >= n {
            s - n
        } else {
            s
        }
    }
    #[inline(always)]
    fn add(&self, a: u32, b: u32) -> u32 {
        let n = self.n;
        if a == n {
            return b;
        }
        if b == n {
            return a;
        }
        let d = if b >= a { b - a } else { b + n - a };
        let z = self.zech[d as usize];
        if z == n {
            return n;
        }
        let s = a + z;
        if s >= n {
            s - n
        } else {
            s
        }
    }
    #[inline(always)]
    fn neg(&self, a: u32) -> u32 {
        let n = self.n;
        if a == n {
            return n;
        }
        let s = a + self.half;
        if s >= n {
            s - n
        } else {
            s
        }
    }
    #[inline(always)]
    fn sub(&self, a: u32, b: u32) -> u32 {
        self.add(a, self.neg(b))
    }
    #[inline(always)]
    fn inv(&self, a: u32) -> u32 {
        assert!(a != self.n, "inverse of zero");
        if a == 0 {
            0
        } else {
            self.n - a
        }
    }
    #[inline(always)]
    fn pow_log(&self, a: u32, e: u32) -> u32 {
        if e == 0 {
            return 0;
        }
        if a == self.n {
            return self.n;
        }
        ((a as u64 * e as u64) % self.n as u64) as u32
    }
    #[inline(always)]
    fn idx_of(&self, l: u32) -> u32 {
        if l == self.n {
            0
        } else {
            self.exp[l as usize]
        }
    }
    fn from_fp(&self, c: u32) -> u32 {
        self.log[(c % P) as usize]
    }

    /// Compare Zech arithmetic and packed addition with direct polynomial-basis arithmetic.
    fn selftest(&self, pairs: u32, seed: u64) -> bool {
        let k = self.k;
        let mut rng = SplitMix64(seed);
        for _ in 0..pairs {
            let a = (rng.next() % self.q as u64) as u32;
            let b = (rng.next() % self.q as u64) as u32;
            let c = (rng.next() % self.q as u64) as u32;
            let (da, db, dc) = (decode(a, k), decode(b, k), decode(c, k));
            let mut ds = [0u32; 4];
            for i in 0..k {
                ds[i] = (da[i] + db[i]) % P;
            }
            let (la, lb, lc) = (self.log[a as usize], self.log[b as usize], self.log[c as usize]);
            if self.idx_of(self.add(la, lb)) != encode(&ds, k) {
                return false;
            }
            if padd(pack(&da, k), pack(&db, k)) != pack(&ds, k) {
                return false;
            }
            let pm = fp_mulmod(&da, &db, &self.modulus, k);
            if self.idx_of(self.mul(la, lb)) != encode(&pm, k) {
                return false;
            }
            let mut dn = [0u32; 4];
            for i in 0..k {
                dn[i] = (P - da[i]) % P;
            }
            if self.idx_of(self.neg(la)) != encode(&dn, k) {
                return false;
            }
            if a != 0 {
                let ia = decode(self.idx_of(self.inv(la)), k);
                if !is_one(&fp_mulmod(&da, &ia, &self.modulus, k), k) {
                    return false;
                }
            }
            // distributivity a*(b + c) = a*b + a*c in Zech form, and equal to the polynomial-basis value
            let lhs = self.mul(la, self.add(lb, lc));
            if lhs != self.add(self.mul(la, lb), self.mul(la, lc)) {
                return false;
            }
            let mut dbc = [0u32; 4];
            for i in 0..k {
                dbc[i] = (db[i] + dc[i]) % P;
            }
            if self.idx_of(lhs) != encode(&fp_mulmod(&da, &dbc, &self.modulus, k), k) {
                return false;
            }
        }
        true
    }

    // ---- polynomials over F_q, coefficients as logs, index = degree

    fn mulmod(&self, a: &[u32; 4], b: &[u32; 4], hm: &[u32; 4], d: usize) -> [u32; 4] {
        let n = self.n;
        let mut pr = [n; 7];
        for i in 0..d {
            let ai = a[i];
            if ai == n {
                continue;
            }
            for j in 0..d {
                let bj = b[j];
                if bj == n {
                    continue;
                }
                pr[i + j] = self.add(pr[i + j], self.mul(ai, bj));
            }
        }
        for top in (d..2 * d - 1).rev() {
            let c = pr[top];
            if c == n {
                continue;
            }
            pr[top] = n;
            let nc = self.neg(c);
            for j in 0..d {
                if hm[j] == n {
                    continue;
                }
                pr[top - d + j] = self.add(pr[top - d + j], self.mul(nc, hm[j]));
            }
        }
        [pr[0], pr[1], pr[2], pr[3]]
    }

    fn mulxmod(&self, r: &[u32; 4], hm: &[u32; 4], d: usize) -> [u32; 4] {
        let n = self.n;
        let mut s = [n; 5];
        s[1..(d + 1)].copy_from_slice(&r[..d]);
        let c = s[d];
        s[d] = n;
        if c != n {
            let nc = self.neg(c);
            for j in 0..d {
                s[j] = self.add(s[j], self.mul(nc, hm[j]));
            }
        }
        [s[0], s[1], s[2], s[3]]
    }

    fn deg(&self, a: &[u32; 5]) -> Option<usize> {
        (0..5).rev().find(|&i| a[i] != self.n)
    }

    fn gcd_deg(&self, a: [u32; 5], b: [u32; 5]) -> usize {
        self.gcd_poly(a, b).1
    }

    /// gcd (not normalised) and its degree.
    fn gcd_poly(&self, mut a: [u32; 5], mut b: [u32; 5]) -> ([u32; 5], usize) {
        loop {
            let db = match self.deg(&b) {
                None => return (a, self.deg(&a).expect("gcd of two zero polynomials")),
                Some(x) => x,
            };
            let il = self.inv(b[db]);
            while let Some(da) = self.deg(&a) {
                if da < db {
                    break;
                }
                let nc = self.neg(self.mul(a[da], il));
                for j in 0..=db {
                    a[da - db + j] = self.add(a[da - db + j], self.mul(nc, b[j]));
                }
                assert!(a[da] == self.n, "exact cancellation failed in gcd");
            }
            std::mem::swap(&mut a, &mut b);
        }
    }

    /// Number of distinct roots in F_q of h (logs, index = degree, deg <= 4):
    /// deg gcd(h, x^q - x); the zero polynomial has q roots.
    fn roots(&self, h: &[u32; 5]) -> u64 {
        let n = self.n;
        let d = match self.deg(h) {
            None => return self.q as u64,
            Some(d) => d,
        };
        if d == 0 {
            return 0;
        }
        if d == 1 {
            return 1;
        }
        let il = self.inv(h[d]);
        let mut hm = [n; 4];
        for i in 0..d {
            hm[i] = self.mul(h[i], il);
        }
        let mut r = [n; 4];
        r[1] = 0; // x (deg 1 < d)
        let q = self.q;
        let top = 31 - q.leading_zeros();
        for b in (0..top).rev() {
            r = self.mulmod(&r, &r, &hm, d);
            if (q >> b) & 1 == 1 {
                r = self.mulxmod(&r, &hm, d);
            }
        }
        let mut t = [n; 5];
        t[..d].copy_from_slice(&r[..d]);
        t[1] = self.sub(t[1], 0); // x^q - x mod h
        let mut a = [n; 5];
        a[..d].copy_from_slice(&hm[..d]);
        a[d] = 0;
        self.gcd_deg(a, t) as u64
    }
}

struct SplitMix64(u64);
impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

fn par_sum<F: Fn(usize) -> u64 + Sync>(threads: usize, total: usize, f: F) -> u64 {
    const B: usize = 64;
    let next = AtomicUsize::new(0);
    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads.max(1))
            .map(|_| {
                let (f, next) = (&f, &next);
                sc.spawn(move || {
                    let mut acc = 0u64;
                    loop {
                        let s = next.fetch_add(B, Ordering::Relaxed);
                        if s >= total {
                            break;
                        }
                        for t in s..(s + B).min(total) {
                            acc += f(t);
                        }
                    }
                    acc
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().expect("worker panicked")).sum()
    })
}

fn par_sum3<F: Fn(usize) -> [u64; 3] + Sync>(threads: usize, total: usize, f: F) -> [u64; 3] {
    const B: usize = 64;
    let next = AtomicUsize::new(0);
    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads.max(1))
            .map(|_| {
                let (f, next) = (&f, &next);
                sc.spawn(move || {
                    let mut acc = [0u64; 3];
                    loop {
                        let s = next.fetch_add(B, Ordering::Relaxed);
                        if s >= total {
                            break;
                        }
                        for t in s..(s + B).min(total) {
                            let r = f(t);
                            for i in 0..3 {
                                acc[i] += r[i];
                            }
                        }
                    }
                    acc
                })
            })
            .collect();
        let mut tot = [0u64; 3];
        for h in hs {
            let r = h.join().expect("worker panicked");
            for i in 0..3 {
                tot[i] += r[i];
            }
        }
        tot
    })
}

/// Element number t of F_q in a fixed enumeration: t = 0 -> 0, t >= 1 -> g^(t-1). Returns a log.
#[inline(always)]
fn nth(fld: &Field, t: usize) -> u32 {
    if t == 0 {
        fld.n
    } else {
        (t - 1) as u32
    }
}

// ---------------------------------------------------------------- counting C

/// Method A: square-count table.
fn count_c_sqtable(fld: &Field, f: &[u32]) -> u64 {
    assert!(f.len() % 2 == 0 && f[f.len() - 1] % P != 0, "odd-degree model expected");
    let n = fld.n;
    let mut sq = vec![0u8; fld.q as usize];
    sq[0] = 1;
    for l in 0..n {
        let s = ((2 * l as u64) % n as u64) as usize;
        sq[fld.exp[s] as usize] += 1;
    }
    assert_eq!(sq.iter().map(|&x| x as u64).sum::<u64>(), fld.q as u64);
    let fl: Vec<u32> = f.iter().map(|&c| fld.from_fp(c)).collect();
    let mut aff = 0u64;
    for t in 0..fld.q as usize {
        let x = nth(fld, t);
        let mut v = n;
        for &c in fl.iter().rev() {
            v = fld.add(fld.mul(v, x), c);
        }
        aff += sq[fld.idx_of(v) as usize] as u64;
    }
    aff + 1 // one point at infinity (odd degree)
}

/// Method B: parity of the discrete log, f(x) evaluated by packed addition (no Zech table).
fn count_c_parity(fld: &Field, f: &[u32]) -> u64 {
    assert!(f.len() % 2 == 0 && f[f.len() - 1] % P != 0, "odd-degree model expected");
    let n = fld.n as u64;
    let fl: Vec<u32> = f.iter().map(|&c| fld.from_fp(c)).collect();
    let pts = |pk: u32| -> u64 {
        let idx = unpack_idx(pk, fld.k);
        if idx == 0 {
            1
        } else if fld.log[idx as usize] % 2 == 0 {
            2
        } else {
            0
        }
    };
    let c0 = fld.packed[fl[0] as usize];
    let mut aff = pts(c0); // x = 0
    for l in 0..n {
        let mut s = c0;
        for (j, &lc) in fl.iter().enumerate().skip(1) {
            if lc == fld.n {
                continue;
            }
            let e = ((lc as u64 + j as u64 * l) % n) as usize;
            s = padd(s, fld.packed[e]);
        }
        aff += pts(s);
    }
    aff + 1
}

// ---------------------------------------------------------------- counting X

struct XCount {
    total: u64,
    affine: u64,
    at_infinity: u64,
    special: u64,
}

fn coeff_logs(fld: &Field, monos: &[Mono]) -> Vec<(u32, u32, u32, u32)> {
    for m in monos {
        assert_eq!(m.1 + m.2 + m.3, 4, "not a homogeneous quartic");
    }
    monos
        .iter()
        .filter(|m| m.0 % P != 0)
        .map(|m| (fld.from_fp(m.0), m.1, m.2, m.3))
        .collect()
}

/// Method A: projection from [1:0:0]; fibres over [y0:1] and [1:0].
fn count_x_fibres(fld: &Field, monos: &[Mono], threads: usize) -> XCount {
    let n = fld.n;
    let cl = coeff_logs(fld, monos);
    let affine = par_sum(threads, fld.q as usize, |t| {
        let y0 = nth(fld, t);
        let mut h = [n; 5];
        for &(lc, i, j, _l) in &cl {
            h[i as usize] = fld.add(h[i as usize], fld.mul(lc, fld.pow_log(y0, j)));
        }
        fld.roots(&h)
    });
    let mut h = [n; 5];
    for &(lc, i, _j, l) in &cl {
        if l == 0 {
            h[i as usize] = fld.add(h[i as usize], lc);
        }
    }
    let at_infinity = fld.roots(&h);
    let g100: u32 = monos.iter().filter(|m| m.2 == 0 && m.3 == 0).map(|m| m.0).sum::<u32>() % P;
    let special = if g100 == 0 { 1 } else { 0 };
    XCount { total: affine + at_infinity + special, affine, at_infinity, special }
}

fn coeff_logs_any(fld: &Field, monos: &[Mono]) -> Vec<(u32, u32, u32, u32)> {
    monos
        .iter()
        .filter(|m| m.0 % P != 0)
        .map(|m| (fld.from_fp(m.0), m.1, m.2, m.3))
        .collect()
}

/// Partial derivative of a monomial list with respect to variable 0 (x), 1 (y) or 2 (z).
fn deriv(monos: &[Mono], var: usize) -> Vec<Mono> {
    monos
        .iter()
        .filter_map(|m| {
            let mut d = [m.1, m.2, m.3];
            let e = d[var];
            if e == 0 {
                return None;
            }
            d[var] -= 1;
            Some(((m.0 % P) * (e % P) % P, d[0], d[1], d[2]))
        })
        .collect()
}

fn eval_monos(fld: &Field, cl: &[(u32, u32, u32, u32)], x: u32, y: u32, z: u32) -> u32 {
    let mut v = fld.n;
    for &(lc, i, j, l) in cl {
        let t = fld.mul(fld.mul(lc, fld.pow_log(x, i)), fld.mul(fld.pow_log(y, j), fld.pow_log(z, l)));
        v = fld.add(v, t);
    }
    v
}

/// Exact search for singular points of X in P^2(F_q). On the fibre [x : y0 : z0] of the
/// projection from [1:0:0], G_x = h'(x), so a singular point is an F_q-root of gcd(h, h');
/// at each such root all of G, G_x, G_y, G_z are evaluated.
/// Returns [fibres with deg gcd(h, h') >= 1, F_q-roots of those gcds, singular points].
fn singular_check(fld: &Field, monos: &[Mono], threads: usize) -> [u64; 3] {
    let n = fld.n;
    let g0 = coeff_logs(fld, monos);
    let gx = coeff_logs_any(fld, &deriv(monos, 0));
    let gy = coeff_logs_any(fld, &deriv(monos, 1));
    let gz = coeff_logs_any(fld, &deriv(monos, 2));
    let g100: u32 = monos.iter().filter(|m| m.2 == 0 && m.3 == 0).map(|m| m.0).sum::<u32>() % P;
    assert!(g100 != 0, "[1:0:0] lies on the curve; the fibre argument needs it off the curve");
    let fibre = |y0: u32, z0: u32| -> [u64; 3] {
        let mut h = [n; 5];
        for &(lc, i, j, l) in &g0 {
            h[i as usize] = fld.add(h[i as usize], fld.mul(lc, fld.mul(fld.pow_log(y0, j), fld.pow_log(z0, l))));
        }
        assert!(fld.deg(&h).is_some(), "a line through [1:0:0] lies on the curve");
        let mut hd = [n; 5];
        for i in 1..5 {
            if h[i] != n {
                hd[i - 1] = fld.mul(fld.from_fp(i as u32), h[i]);
            }
        }
        let (g, dg) = fld.gcd_poly(h, hd);
        if dg == 0 {
            return [0, 0, 0];
        }
        let (mut cand, mut sing) = (0u64, 0u64);
        for t in 0..fld.q as usize {
            let x = nth(fld, t);
            let mut v = n;
            for i in (0..=dg).rev() {
                v = fld.add(fld.mul(v, x), g[i]);
            }
            if v != n {
                continue;
            }
            cand += 1;
            if [&g0, &gx, &gy, &gz].iter().all(|c| eval_monos(fld, c, x, y0, z0) == n) {
                sing += 1;
            }
        }
        [1, cand, sing]
    };
    let a = par_sum3(threads, fld.q as usize, |t| fibre(nth(fld, t), 0));
    let b = fibre(0, n); // fibre [1:0]: y0 = 1, z0 = 0
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// Zeros in F_q of sum_j d_j t^j (d_j as logs, j <= 4), by evaluating at every t.
fn zeros_exhaustive(fld: &Field, d: &[u32; 5]) -> u64 {
    let n = fld.n;
    let pk = &fld.packed;
    let mut cnt = if d[0] == n { 1 } else { 0 }; // t = 0
    let c0 = pk[d[0] as usize];
    let mut l = [n; 5];
    let mut lim = [u32::MAX; 5];
    let mut stp = [0u32; 5];
    for j in 1..5 {
        if d[j] != n {
            l[j] = d[j];
            lim[j] = n;
            stp[j] = j as u32;
        }
    }
    let (mut l1, mut l2, mut l3, mut l4) = (l[1], l[2], l[3], l[4]);
    for _ in 0..n {
        let s = padd(
            padd(c0, pk[l1 as usize]),
            padd(padd(pk[l2 as usize], pk[l3 as usize]), pk[l4 as usize]),
        );
        cnt += (s == 0) as u64;
        l1 += stp[1];
        if l1 >= lim[1] {
            l1 -= n;
        }
        l2 += stp[2];
        if l2 >= lim[2] {
            l2 -= n;
        }
        l3 += stp[3];
        if l3 >= lim[3] {
            l3 -= n;
        }
        l4 += stp[4];
        if l4 >= lim[4] {
            l4 -= n;
        }
    }
    cnt
}

/// Method B: every affine (x, y) (outer x, inner y), then [1:y:0] and [0:1:0].
fn count_x_exhaustive(fld: &Field, monos: &[Mono], threads: usize) -> XCount {
    let n = fld.n;
    let k = fld.k;
    let cl = coeff_logs(fld, monos);
    let affine = par_sum(threads, fld.q as usize, |t| {
        let x0 = nth(fld, t);
        let mut acc = [0u32; 5];
        for &(lc, i, j, _l) in &cl {
            let term = if i == 0 {
                lc
            } else if x0 == n {
                n
            } else {
                ((lc as u64 + i as u64 * x0 as u64) % n as u64) as u32
            };
            acc[j as usize] = padd(acc[j as usize], fld.packed[term as usize]);
        }
        let d = acc.map(|a| fld.log[unpack_idx(a, k) as usize]);
        zeros_exhaustive(fld, &d)
    });
    let mut e = [0u32; 5];
    for m in monos {
        if m.3 == 0 {
            e[m.2 as usize] = (e[m.2 as usize] + m.0) % P;
        }
    }
    let at_infinity = zeros_exhaustive(fld, &e.map(|c| fld.from_fp(c)));
    let g010: u32 = monos.iter().filter(|m| m.1 == 0 && m.3 == 0).map(|m| m.0).sum::<u32>() % P;
    let special = if g010 == 0 { 1 } else { 0 };
    XCount { total: affine + at_infinity + special, affine, at_infinity, special }
}

// ---------------------------------------------------------------- Frobenius data

struct Frob {
    s: [i128; 3],
    e: [i128; 3],
    div2: bool,
    div3: bool,
    charpoly: [i128; 7], // T^0..T^6 of det(T - Frob)
    lpoly: [i128; 7],    // T^0..T^6 of L(T) = T^6 P(1/T)
    lkey: [i128; 3],
    j: i128,
    j_smallest_factor: i128,
    j_prime: bool,
    weil_sk: [bool; 3],
    real_weil_disc: i128,
    real_weil_shifted: [i128; 4],
    real_weil_ok: bool,
    s4: i128,
    n4_pred: i128,
}

fn smallest_factor(n: i128) -> i128 {
    if n < 2 {
        return n;
    }
    let mut d = 2i128;
    while d * d <= n {
        if n % d == 0 {
            return d;
        }
        d += 1;
    }
    n
}

fn frob(nk: &[u64]) -> Frob {
    let p = P as i128;
    let n = [nk[0] as i128, nk[1] as i128, nk[2] as i128];
    let s = [p + 1 - n[0], p * p + 1 - n[1], p * p * p + 1 - n[2]];
    let e1 = s[0];
    let num2 = e1 * s[0] - s[1];
    let e2 = num2 / 2;
    let num3 = e2 * s[0] - e1 * s[1] + s[2];
    let e3 = num3 / 3;
    let charpoly = [p * p * p, -p * p * e1, p * e2, -e3, e2, -e1, 1];
    let lpoly = [1, -e1, e2, -e3, p * e2, -p * p * e1, p * p * p];
    let j: i128 = charpoly.iter().sum();
    let sf = smallest_factor(j);
    // real Weil polynomial h(u) = u^3 + a u^2 + b u + c with P(T) = T^3 h(T + p/T)
    let (a, b, c) = (-e1, e2 - 3 * p, -e3 + 2 * p * e1);
    let disc = 18 * a * b * c - 4 * a * a * a * c + a * a * b * b - 4 * b * b * b - 27 * c * c;
    // k(w) = -h(sqrt w) h(-sqrt w) has roots u_i^2; K(v) = k(v + 4p)
    let (ka, kb, kc) = (2 * b - a * a, b * b - 2 * a * c, -c * c);
    let t = 4 * p;
    let shifted = [1, 3 * t + ka, 3 * t * t + 2 * ka * t + kb, t * t * t + ka * t * t + kb * t + kc];
    let e4 = p * e2;
    let s4 = e1 * s[2] - e2 * s[1] + e3 * s[0] - 4 * e4;
    Frob {
        s,
        e: [e1, e2, e3],
        div2: num2 % 2 == 0,
        div3: num3 % 3 == 0,
        charpoly,
        lpoly,
        lkey: [-e1, e2, -e3],
        j,
        j_smallest_factor: sf,
        j_prime: j >= 2 && sf == j,
        weil_sk: [s[0] * s[0] <= 36 * p, s[1] * s[1] <= 36 * p * p, s[2] * s[2] <= 36 * p * p * p],
        real_weil_disc: disc,
        real_weil_shifted: shifted,
        real_weil_ok: disc >= 0 && shifted.iter().all(|&x| x >= 0),
        s4,
        n4_pred: p.pow(4) + 1 - s4,
    }
}

fn frob_json(f: &Frob) -> J {
    obj(vec![
        ("s_k", arr(&f.s)),
        ("e_1_2_3", arr(&f.e)),
        ("newton_e2_divisible_by_2", jb(f.div2)),
        ("newton_e3_divisible_by_3", jb(f.div3)),
        ("charpoly_T0_to_T6", arr(&f.charpoly)),
        ("lpoly_T0_to_T6", arr(&f.lpoly)),
        ("L_key_minus_e1_e2_minus_e3", arr(&f.lkey)),
        ("J_order", num(f.j)),
        ("J_smallest_factor_trial_division", num(f.j_smallest_factor)),
        ("J_prime", jb(f.j_prime)),
        ("weil_s1_sq_le_36p", jb(f.weil_sk[0])),
        ("weil_sk_sq_le_36p^k_k123", J::Arr(f.weil_sk.iter().map(|&b| jb(b)).collect())),
        ("real_weil_poly_discriminant", num(f.real_weil_disc)),
        ("real_weil_K(v)=k(v+4p)_coeffs_high_to_low", arr(&f.real_weil_shifted)),
        ("all_eigenvalues_abs_sqrt_p_exact", jb(f.real_weil_ok)),
        ("s4_predicted", num(f.s4)),
        ("N4_predicted", num(f.n4_pred)),
    ])
}

// ---------------------------------------------------------------- published inputs

fn parse_terms(s: &str) -> Vec<(u32, [u32; 3])> {
    let mut out = Vec::new();
    for raw in s.split('+') {
        let t: Vec<char> = raw.chars().filter(|c| !c.is_whitespace()).collect();
        assert!(!t.is_empty(), "empty term in {s:?}");
        let mut i = 0;
        let mut coef = 0u32;
        let mut has = false;
        while i < t.len() && t[i].is_ascii_digit() {
            coef = coef * 10 + t[i].to_digit(10).unwrap();
            i += 1;
            has = true;
        }
        if !has {
            coef = 1;
        }
        let mut e = [0u32; 3];
        while i < t.len() {
            let v = match t[i] {
                'x' => 0,
                'y' => 1,
                'z' => 2,
                c => panic!("unexpected {c:?} in term {raw:?}"),
            };
            i += 1;
            let mut ex = 1;
            if i < t.len() && t[i] == '^' {
                i += 1;
                ex = 0;
                let s0 = i;
                while i < t.len() && t[i].is_ascii_digit() {
                    ex = ex * 10 + t[i].to_digit(10).unwrap();
                    i += 1;
                }
                assert!(i > s0, "missing exponent in {raw:?}");
            }
            e[v] += ex;
        }
        out.push((coef, e));
    }
    out
}

fn published_inputs(md: &str) -> (String, String, Vec<u32>, Vec<Mono>) {
    let fl = md.lines().find(|l| l.contains("Example [comp] (p = 47")).expect("p = 47 example line");
    let a = fl.find("`f = ").expect("`f = ") + 5;
    let rest = &fl[a..];
    let fstr = rest[..rest.find('`').expect("closing backtick")].to_string();
    let mut f = vec![0u32; 8];
    for (c, e) in parse_terms(&fstr) {
        assert!(e[1] == 0 && e[2] == 0, "f has a non-x variable");
        assert!(e[0] <= 7);
        f[e[0] as usize] = (f[e[0] as usize] + c) % P;
    }
    let lines: Vec<&str> = md.lines().collect();
    let xs: Vec<usize> = (0..lines.len()).filter(|&i| lines[i].trim_start().starts_with("X: ")).collect();
    assert_eq!(xs.len(), 1, "expected exactly one 'X: ' line");
    let mut xstr = String::new();
    let mut i = xs[0];
    loop {
        let l = if i == xs[0] { lines[i].trim_start().strip_prefix("X: ").unwrap() } else { lines[i] };
        if let Some(c) = l.find("= 0") {
            xstr.push_str(&l[..c]);
            break;
        }
        xstr.push_str(l);
        xstr.push(' ');
        i += 1;
    }
    let xstr = xstr.split_whitespace().collect::<Vec<_>>().join(" ");
    let mut monos: Vec<Mono> = Vec::new();
    for (c, e) in parse_terms(&xstr) {
        if let Some(m) = monos.iter_mut().find(|m| (m.1, m.2, m.3) == (e[0], e[1], e[2])) {
            m.0 = (m.0 + c) % P;
        } else {
            monos.push((c % P, e[0], e[1], e[2]));
        }
    }
    (fstr, xstr, f, monos)
}

fn same_monos(a: &[Mono], b: &[Mono]) -> bool {
    let norm = |v: &[Mono]| {
        let mut w: Vec<Mono> = v.iter().filter(|m| m.0 % P != 0).map(|m| (m.0 % P, m.1, m.2, m.3)).collect();
        w.sort_by_key(|m| (m.1, m.2, m.3));
        w
    };
    norm(a) == norm(b)
}

fn monos_json(m: &[Mono]) -> J {
    J::Arr(m.iter().map(|t| arr(&[t.0, t.1, t.2, t.3])).collect())
}

// ---------------------------------------------------------------- environment

fn cmd(args: &[&str]) -> String {
    match std::process::Command::new(args[0]).args(&args[1..]).output() {
        Ok(o) => String::from_utf8_lossy(&o.stdout).trim_end().to_string(),
        Err(e) => format!("<failed: {e}>"),
    }
}

fn read(path: &str) -> Vec<u8> {
    std::fs::read(path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"))
}

/// Bytes of `path` at `commit` from the git object store (immune to a moving worktree).
fn git_show(repo: &str, commit: &str, path: &str) -> Vec<u8> {
    let o = std::process::Command::new("git")
        .args(["-C", repo, "show", &format!("{commit}:{path}")])
        .output()
        .expect("run git show");
    assert!(o.status.success(), "git show {commit}:{path} failed: {}", String::from_utf8_lossy(&o.stderr));
    o.stdout
}

// ---------------------------------------------------------------- main

struct Check {
    name: String,
    ok: bool,
    detail: String,
}

fn main() {
    let t_all = Instant::now();
    let args: Vec<String> = std::env::args().collect();
    let mut repo = String::from(".");
    let mut out = String::new();
    let mut commit = String::new();
    let mut threads = std::thread::available_parallelism().map(|x| x.get()).unwrap_or(1);
    let mut do_k4 = true;
    let mut do_brute3 = true;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--repo" => {
                repo = args[i + 1].clone();
                i += 1;
            }
            "--out" => {
                out = args[i + 1].clone();
                i += 1;
            }
            "--commit" => {
                commit = args[i + 1].clone();
                i += 1;
            }
            "--threads" => {
                threads = args[i + 1].parse().expect("--threads N");
                i += 1;
            }
            "--no-k4" => do_k4 = false,
            "--no-brute3" => do_brute3 = false,
            a => panic!("unknown argument {a}"),
        }
        i += 1;
    }
    assert!(!out.is_empty(), "--out PATH is required");
    assert!(commit.len() == 40 && commit.chars().all(|c| c.is_ascii_hexdigit()), "--commit <40-hex sha> is required");
    let study = "research/g3_affine_isogeny_points_20261202";
    let p_json = format!("{study}/data/verify_p47.json");
    let p_log = format!("{study}/reports/run_p47.log");
    let p_md = "research/g3_affine_isogeny_20261123/RESULTS.md".to_string();
    let src_disk = concat!(env!("CARGO_MANIFEST_DIR"), "/src/main.rs");

    assert_eq!(sha256(b"abc"), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad", "sha256 self-test");

    // ---- environment and bindings
    let head = cmd(&["git", "-C", &repo, "rev-parse", "HEAD"]);
    let tracked = cmd(&["git", "-C", &repo, "status", "--porcelain", "--untracked-files=no"]);
    let untracked = cmd(&["git", "-C", &repo, "status", "--porcelain", "--", study]);
    let study_diff = cmd(&["git", "-C", &repo, "diff", "--stat", &commit, "HEAD", "--", study]);
    let rustc_vv = cmd(&["rustc", "-vV"]);
    let cargo_v = cmd(&["cargo", "-V"]);
    let exe = std::env::current_exe().expect("current_exe");
    let exe_sha = sha256(&read(exe.to_str().unwrap()));
    let src_embedded_sha = sha256(SELF_SRC);
    let src_disk_sha = sha256(&read(src_disk));
    let cpu = std::fs::read_to_string("/proc/cpuinfo")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with("model name")).map(|l| l.split(':').nth(1).unwrap_or("").trim().to_string()))
        .unwrap_or_default();

    // ---- producer record, read with strict keys before any counting
    let commit_resolved = cmd(&["git", "-C", &repo, "rev-parse", &format!("{commit}^{{commit}}")]);
    assert_eq!(commit_resolved, commit, "--commit does not name a commit in {repo}");
    let pj_bytes = git_show(&repo, &commit, &p_json);
    let pj_sha = sha256(&pj_bytes);
    let pj_wt_same = std::fs::read(format!("{repo}/{p_json}")).map(|b| b == pj_bytes).unwrap_or(false);
    let pj = parse_json(std::str::from_utf8(&pj_bytes).unwrap());
    let pl_bytes = git_show(&repo, &commit, &p_log);
    let pl_sha = sha256(&pl_bytes);
    let pl_wt_same = std::fs::read(format!("{repo}/{p_log}")).map(|b| b == pl_bytes).unwrap_or(false);
    let pl_text = String::from_utf8(pl_bytes).unwrap();
    let md_bytes = git_show(&repo, &commit, &p_md);
    let md_sha = sha256(&md_bytes);
    let md_wt_same = std::fs::read(format!("{repo}/{p_md}")).map(|b| b == md_bytes).unwrap_or(false);
    let md_text = String::from_utf8(md_bytes).unwrap();

    let prod_p = pj.key("p").int();
    let lab = pj.key("lab");
    let lab_f = lab.key("f").ints();
    let lab_j = lab.key("J_order").int();
    let lab_pj = lab.key("P_J").ints();
    let lab_x = [lab.key("X_counts").key("N1").int(), lab.key("X_counts").key("N2").int(), lab.key("X_counts").key("N3").int()];
    let comp = pj.key("computed");
    let k3 = ["1", "2", "3"];
    let pc_c: Vec<i128> = k3.iter().map(|k| comp.key("C_counts").key(k).int()).collect();
    let pc_x: Vec<i128> = k3.iter().map(|k| comp.key("X_counts").key(k).int()).collect();
    let pc_cp = comp.key("charpoly");
    let pc_xp = comp.key("X_charpoly");
    let (pc_c_s, pc_c_e, pc_c_ord, pc_c_l) = (pc_cp.key("s").ints(), pc_cp.key("e").ints(), pc_cp.key("order").int(), pc_cp.key("Lpoly").ints());
    let (pc_x_s, pc_x_e, pc_x_ord, pc_x_l) = (pc_xp.key("s").ints(), pc_xp.key("e").ints(), pc_xp.key("order").int(), pc_xp.key("Lpoly").ints());
    let pc_j = comp.key("J_order").int();
    let pc_jprime = comp.key("J_order_prime").boolean();
    let pj_checks: Vec<(String, bool)> = pj
        .key("checks")
        .entries()
        .iter()
        .filter(|(k, _)| !k.starts_with('_'))
        .map(|(k, v)| (k.clone(), v.boolean()))
        .collect();
    let pj_wall = match pj.key("wall_seconds") {
        J::Num(s) => s.clone(),
        o => panic!("wall_seconds not a number: {o:?}"),
    };
    let log_line = pl_text.lines().find(|l| l.starts_with("CHECKS: ")).expect("CHECKS: line in producer log");
    let log_checks_j = parse_json(log_line.strip_prefix("CHECKS: ").unwrap());
    let log_checks: Vec<(String, bool)> = log_checks_j.entries().iter().map(|(k, v)| (k.clone(), v.boolean())).collect();
    let log_wall = pl_text
        .lines()
        .find(|l| l.starts_with("wrote data/verify_p47.json"))
        .map(|l| l.to_string())
        .unwrap_or_default();

    // ---- inputs: published text vs dispatch transcription
    let (fstr, xstr, f_pub, x_pub) = published_inputs(&md_text);
    let f_match = f_pub == F_DISPATCH.to_vec();
    let x_match = same_monos(&x_pub, &X_DISPATCH);
    let lab_f_match = lab_f.iter().map(|&x| x as u32).collect::<Vec<_>>() == F_DISPATCH.to_vec();
    assert!(f_match && x_match, "published inputs differ from the dispatch transcription");
    let f_c: Vec<u32> = f_pub.clone();
    let x_m: Vec<Mono> = x_pub.clone();
    let f_sqfree = fp_squarefree(&f_c);
    println!("[pcc:unverified] P1 native replay  validated_commit={commit}  head_at_run={head}  threads={threads}");
    println!("inputs: f(RESULTS.md) == dispatch: {f_match}; X(RESULTS.md) == dispatch: {x_match}; f squarefree over F_47: {f_sqfree}");

    // ---- controls
    let mut f_ctl = f_c.clone();
    f_ctl[0] = (f_ctl[0] + 1) % P; // 33 -> 34
    let mut x_ctl = x_m.clone();
    for m in x_ctl.iter_mut() {
        if (m.1, m.2, m.3) == (0, 4, 0) {
            m.0 = (m.0 + 1) % P; // y^4: 8 -> 9
        }
    }
    // positive control for the singularity search: zero the z^4, x z^3, y z^3 coefficients,
    // which makes [0:0:1] a singular point.
    let mut x_singpos = x_m.clone();
    for m in x_singpos.iter_mut() {
        if m.3 >= 3 {
            m.0 = 0;
        }
    }
    let mut x_sing: Vec<[u64; 3]> = Vec::new();
    let mut x_sing_pos: Vec<[u64; 3]> = Vec::new();

    // ---- counts
    let mut fields_j = Vec::new();
    let mut c_a = Vec::new();
    let mut c_b = Vec::new();
    let mut x_a = Vec::new();
    let mut x_b: Vec<Option<u64>> = Vec::new();
    let mut x_a_parts = Vec::new();
    let mut x_b_parts = Vec::new();
    let mut cc_a = Vec::new();
    let mut cc_b = Vec::new();
    let mut xc_a = Vec::new();
    let mut xc_b: Vec<Option<u64>> = Vec::new();
    let mut timing = Vec::new();
    let kmax = if do_k4 { 4 } else { 3 };
    for k in 1..=kmax {
        let fld = Field::new(k);
        println!(
            "F_47^{k}: q={} modulus(low->high, monic)={:?} gen(digits)={:?} bijective={} selftest={} build={:.3}s",
            fld.q,
            &fld.modulus[..k],
            &fld.gen[..k],
            fld.exp_bijective,
            fld.selftest_ok,
            fld.build_s
        );
        let mut tk: Vec<(String, J)> = vec![("field_build_s".into(), secs(fld.build_s))];
        let t = Instant::now();
        let ca = count_c_sqtable(&fld, &f_c);
        tk.push(("C_method_A_s".into(), secs(t.elapsed().as_secs_f64())));
        let t = Instant::now();
        let cb = count_c_parity(&fld, &f_c);
        tk.push(("C_method_B_s".into(), secs(t.elapsed().as_secs_f64())));
        let t = Instant::now();
        let xa = count_x_fibres(&fld, &x_m, threads);
        tk.push(("X_method_A_s".into(), secs(t.elapsed().as_secs_f64())));
        let brute = k <= 2 || (k == 3 && do_brute3);
        let xb = if brute {
            let t = Instant::now();
            let r = count_x_exhaustive(&fld, &x_m, threads);
            tk.push(("X_method_B_s".into(), secs(t.elapsed().as_secs_f64())));
            Some(r)
        } else {
            None
        };
        println!(
            "  C: A={ca} B={cb}   X: A={} (affine {} + z=0 {} + [1:0:0] {})  B={}",
            xa.total,
            xa.affine,
            xa.at_infinity,
            xa.special,
            xb.as_ref().map(|r| format!("{} (affine {} + [1:y:0] {} + [0:1:0] {})", r.total, r.affine, r.at_infinity, r.special)).unwrap_or("not run".into())
        );
        // exact singular-point search on X over F_q (premise: X smooth)
        let t = Instant::now();
        let sc = singular_check(&fld, &x_m, threads);
        tk.push(("X_singular_search_s".into(), secs(t.elapsed().as_secs_f64())));
        x_sing.push(sc);
        if k <= 3 {
            let t = Instant::now();
            let sp = singular_check(&fld, &x_singpos, threads);
            tk.push(("singular_search_positive_control_s".into(), secs(t.elapsed().as_secs_f64())));
            x_sing_pos.push(sp);
            println!(
                "  singular search: X flagged fibres {} roots {} singular {};  positive control flagged {} roots {} singular {}",
                sc[0], sc[1], sc[2], sp[0], sp[1], sp[2]
            );
        } else {
            println!("  singular search: X flagged fibres {} roots {} singular {}", sc[0], sc[1], sc[2]);
        }
        // negative controls (k = 1..3 only)
        if k <= 3 {
            let t = Instant::now();
            let cca = count_c_sqtable(&fld, &f_ctl);
            let ccb = count_c_parity(&fld, &f_ctl);
            let xca = count_x_fibres(&fld, &x_ctl, threads).total;
            let xcb = if brute { Some(count_x_exhaustive(&fld, &x_ctl, threads).total) } else { None };
            tk.push(("controls_s".into(), secs(t.elapsed().as_secs_f64())));
            println!("  controls: C' A={cca} B={ccb}   X' A={xca} B={}", xcb.map(|v| v.to_string()).unwrap_or("not run".into()));
            cc_a.push(cca);
            cc_b.push(ccb);
            xc_a.push(xca);
            xc_b.push(xcb);
        }
        fields_j.push(obj(vec![
            ("k", num(k)),
            ("q", num(fld.q)),
            (
                "modulus_low_to_high_monic",
                if k == 1 { st("none (prime field F_47)") } else { arr(&[&fld.modulus[..k], &[1u32][..]].concat()) },
            ),
            ("modulus_rule", st(if k == 1 { "prime field" } else { "lexicographically last monic irreducible (c_{k-1},...,c_0 as base-47 digits, largest first)" })),
            ("modulus_irreducible_bruteforce", jb(fld.irreducible_bruteforce)),
            ("generator_digits_low_to_high", arr(&fld.gen[..k])),
            ("exp_table_bijective_onto_Fq_star", jb(fld.exp_bijective)),
            ("selftest_pairs", num(SELFTEST_PAIRS)),
            ("selftest_seed_splitmix64", num(SELFTEST_SEED_BASE + k as u64)),
            ("selftest_ok", jb(fld.selftest_ok)),
        ]));
        timing.push((format!("k{k}"), J::Obj(tk)));
        c_a.push(ca);
        c_b.push(cb);
        x_a.push(xa.total);
        x_a_parts.push(obj(vec![("k", num(k)), ("affine_z1", num(xa.affine)), ("fibre_1_0_z0", num(xa.at_infinity)), ("point_1_0_0", num(xa.special))]));
        if let Some(r) = &xb {
            x_b_parts.push(obj(vec![("k", num(k)), ("affine_z1", num(r.affine)), ("line_1_y_0", num(r.at_infinity)), ("point_0_1_0", num(r.special))]));
        }
        x_b.push(xb.map(|r| r.total));
    }

    // ---- Frobenius data
    let fc = frob(&c_a[..3]);
    let fx = frob(&x_a[..3]);
    let fcc = frob(&cc_a[..3]);
    let fxc = frob(&xc_a[..3]);
    let p = P as i128;

    // ---- checks (required)
    let mut checks: Vec<Check> = Vec::new();
    let mut ck = |name: &str, ok: bool, detail: String| checks.push(Check { name: name.into(), ok, detail });
    ck("inputs_f_RESULTS_md_equals_dispatch", f_match, format!("{fstr}"));
    ck("inputs_X_RESULTS_md_equals_dispatch", x_match, format!("{xstr}"));
    ck("inputs_producer_lab_f_equals_dispatch", lab_f_match, format!("{lab_f:?}"));
    ck("inputs_producer_p_is_47", prod_p == 47, format!("{prod_p}"));
    ck("C_f_squarefree_over_F47", f_sqfree, "gcd(f, f') = 1".into());
    for k in 0..3 {
        ck(&format!("C_k{}_methods_agree", k + 1), c_a[k] == c_b[k], format!("A={} B={}", c_a[k], c_b[k]));
        ck(&format!("C_k{}_equals_claim", k + 1), c_a[k] == CLAIM_N[k], format!("{} vs {}", c_a[k], CLAIM_N[k]));
        ck(&format!("C_k{}_equals_producer_json", k + 1), c_a[k] as i128 == pc_c[k], format!("{} vs {}", c_a[k], pc_c[k]));
        ck(&format!("X_k{}_methods_agree", k + 1), x_b[k] == Some(x_a[k]), format!("A={} B={:?}", x_a[k], x_b[k]));
        ck(&format!("X_k{}_equals_claim", k + 1), x_a[k] == CLAIM_N[k], format!("{} vs {}", x_a[k], CLAIM_N[k]));
        ck(&format!("X_k{}_equals_producer_json_computed", k + 1), x_a[k] as i128 == pc_x[k], format!("{} vs {}", x_a[k], pc_x[k]));
        ck(&format!("X_k{}_equals_producer_json_lab", k + 1), x_a[k] as i128 == lab_x[k], format!("{} vs {}", x_a[k], lab_x[k]));
    }
    for (nm, f) in [("C", &fc), ("X", &fx)] {
        ck(&format!("{nm}_newton_integral"), f.div2 && f.div3, format!("e2 {} e3 {}", f.div2, f.div3));
        ck(&format!("{nm}_L_key_equals_claim"), f.lkey == CLAIM_LKEY, format!("{:?}", f.lkey));
        ck(&format!("{nm}_J_equals_90523"), f.j == CLAIM_J, format!("{}", f.j));
        ck(&format!("{nm}_J_prime_trial_division"), f.j_prime, format!("smallest factor {}", f.j_smallest_factor));
        ck(&format!("{nm}_weil_s1"), f.weil_sk[0], format!("s1^2 = {} <= 36*47 = {}", f.s[0] * f.s[0], 36 * p));
    }
    ck(
        "X_smooth_no_singular_point_over_F47^k_k1to4",
        x_sing.len() == 4 && x_sing.iter().all(|s| s[2] == 0),
        format!("singular points per k: {:?} (k = 4 required; run without --no-k4)", x_sing.iter().map(|s| s[2]).collect::<Vec<_>>()),
    );
    ck(
        "singular_search_positive_control_detects",
        !x_sing_pos.is_empty() && x_sing_pos[0][2] >= 1,
        format!("singular points found per k: {:?}", x_sing_pos.iter().map(|s| s[2]).collect::<Vec<_>>()),
    );
    ck("P_X_equals_P_J_replay", fc.charpoly == fx.charpoly, format!("{:?}", fx.charpoly));
    ck("P_J_equals_producer_lab_P_J", fc.charpoly.to_vec() == lab_pj, format!("{lab_pj:?}"));
    ck("J_equals_producer_lab_J", fc.j == lab_j, format!("{lab_j}"));
    ck("J_equals_producer_computed_J", fc.j == pc_j && pc_jprime == fc.j_prime, format!("{pc_j} prime={pc_jprime}"));
    ck(
        "C_charpoly_equals_producer_computed",
        fc.s.to_vec() == pc_c_s && fc.e.to_vec() == pc_c_e && fc.j == pc_c_ord && fc.lpoly.to_vec() == pc_c_l,
        format!("s {pc_c_s:?} e {pc_c_e:?} order {pc_c_ord} L {pc_c_l:?}"),
    );
    ck(
        "X_charpoly_equals_producer_computed",
        fx.s.to_vec() == pc_x_s && fx.e.to_vec() == pc_x_e && fx.j == pc_x_ord && fx.lpoly.to_vec() == pc_x_l,
        format!("s {pc_x_s:?} e {pc_x_e:?} order {pc_x_ord} L {pc_x_l:?}"),
    );
    for k in 0..3 {
        ck(&format!("control_C_k{}_count_changed", k + 1), cc_a[k] != c_a[k] && cc_a[k] == cc_b[k], format!("{} (A) {} (B) vs {}", cc_a[k], cc_b[k], c_a[k]));
        ck(
            &format!("control_X_k{}_count_changed", k + 1),
            xc_a[k] != x_a[k] && xc_b[k] == Some(xc_a[k]),
            format!("{} (A) {:?} (B) vs {}", xc_a[k], xc_b[k], x_a[k]),
        );
    }
    let first_fail = checks.iter().find(|c| !c.ok);
    let verdict = match first_fail {
        None => "REPRODUCED".to_string(),
        Some(c) => format!("NOT REPRODUCED: first mismatch {} ({})", c.name, c.detail),
    };

    // ---- supplementary checks (not part of the verdict)
    let mut supp: Vec<(String, J)> = Vec::new();
    for (nm, f) in [("C", &fc), ("X", &fx)] {
        supp.push((format!("{nm}_weil_sk_k123"), J::Arr(f.weil_sk.iter().map(|&b| jb(b)).collect())));
        supp.push((format!("{nm}_all_eigenvalues_abs_sqrt_p_exact"), jb(f.real_weil_ok)));
    }
    if do_k4 {
        supp.push(("C_N4_counted_method_A".into(), num(c_a[3])));
        supp.push(("C_N4_counted_method_B".into(), num(c_b[3])));
        supp.push(("C_N4_predicted_from_L".into(), num(fc.n4_pred)));
        supp.push(("C_N4_match".into(), jb(c_a[3] as i128 == fc.n4_pred && c_b[3] == c_a[3])));
        supp.push(("X_N4_counted_method_A".into(), num(x_a[3])));
        supp.push(("X_N4_predicted_from_L".into(), num(fx.n4_pred)));
        supp.push(("X_N4_match".into(), jb(x_a[3] as i128 == fx.n4_pred)));
    }
    let mism: Vec<String> = pj_checks
        .iter()
        .filter(|(k, v)| log_checks.iter().find(|(lk, _)| lk == k).map(|(_, lv)| lv != v).unwrap_or(true))
        .map(|(k, _)| k.clone())
        .chain(log_checks.iter().filter(|(k, _)| !pj_checks.iter().any(|(pk, _)| pk == k)).map(|(k, _)| k.clone()))
        .collect();

    // ---- report
    for c in &checks {
        println!("{} {}  [{}]", if c.ok { "PASS" } else { "FAIL" }, c.name, c.detail);
    }
    println!("C: s={:?} e={:?} L-key={:?} #J={} prime={} charpoly(T^0..T^6)={:?}", fc.s, fc.e, fc.lkey, fc.j, fc.j_prime, fc.charpoly);
    println!("X: s={:?} e={:?} L-key={:?} #J={} prime={}", fx.s, fx.e, fx.lkey, fx.j, fx.j_prime);
    println!("all |alpha| = sqrt(p) exact: C {} X {}", fc.real_weil_ok, fx.real_weil_ok);
    if do_k4 {
        println!("N4: C counted {} / {} predicted {};  X counted {} predicted {}", c_a[3], c_b[3], fc.n4_pred, x_a[3], fx.n4_pred);
    }
    println!("producer JSON checks vs producer log CHECKS line: mismatched keys {mism:?}");
    let total_s = t_all.elapsed().as_secs_f64();
    println!("VERDICT: {verdict}   (run wall {total_s:.3}s)");

    let ctl_json = |name: &str, what: &str, a: &[u64], b: &[Option<u64>], base: &[u64], fr: &Frob, extra: Vec<(&str, J)>| {
        let mut v = vec![
            ("name", st(name)),
            ("perturbation", st(what)),
            ("counts_method_A", kmap(&a[..3])),
            ("counts_method_B", J::Obj(b[..3].iter().enumerate().map(|(i, x)| ((i + 1).to_string(), x.map(num).unwrap_or(J::Null))).collect())),
            ("unperturbed_counts", kmap(&base[..3])),
            ("changed_k123", J::Arr((0..3).map(|i| jb(a[i] != base[i])).collect())),
            ("formal_frobenius_from_counts", frob_json(fr)),
        ];
        v.extend(extra);
        obj(v)
    };
    let cc_b_opt: Vec<Option<u64>> = cc_b.iter().map(|&x| Some(x)).collect();
    let x_b_all: Vec<J> = x_b.iter().map(|x| x.map(num).unwrap_or(J::Null)).collect();
    let doc = obj(vec![
        ("schema", st("p1-native-replay/v1")),
        ("label", st("[pcc:unverified]")),
        ("study", st(study)),
        ("claim", st("P1: #C(F_47^k) = #X(F_47^k) = 41, 2267, 103469 (k=1..3); L-key (-7,53,-375); #J = 90523 prime; P_X = P_J")),
        ("verdict", st(&verdict)),
        ("validated_commit", st(&commit)),
        ("artifacts_read_from", st("git object store at validated_commit (git show <commit>:<path>), not the worktree")),
        ("head_at_run", st(&head)),
        ("tracked_changes_at_run", st(&tracked)),
        ("study_dir_status_at_run", st(&untracked)),
        ("study_dir_diff_validated_commit_to_head_at_run", st(&study_diff)),
        (
            "binding",
            obj(vec![
                ("binary_path", st(exe.to_str().unwrap())),
                ("binary_sha256", st(&exe_sha)),
                ("src_main_rs_sha256_embedded_at_compile", st(&src_embedded_sha)),
                ("src_main_rs_sha256_on_disk_at_run", st(&src_disk_sha)),
                ("src_embedded_equals_disk", jb(src_embedded_sha == src_disk_sha)),
                ("producer_verify_p47_json", obj(vec![("path", st(&p_json)), ("sha256", st(&pj_sha)), ("worktree_copy_identical", jb(pj_wt_same))])),
                ("producer_run_p47_log", obj(vec![("path", st(&p_log)), ("sha256", st(&pl_sha)), ("worktree_copy_identical", jb(pl_wt_same))])),
                ("published_RESULTS_md", obj(vec![("path", st(&p_md)), ("sha256", st(&md_sha)), ("worktree_copy_identical", jb(md_wt_same))])),
                ("producer_src_read", jb(false)),
            ]),
        ),
        (
            "environment",
            obj(vec![
                ("rustc_vV", st(&rustc_vv)),
                ("cargo_V", st(&cargo_v)),
                ("cpu", st(&cpu)),
                ("threads", num(threads)),
                ("args", J::Arr(args.iter().map(|a| st(a)).collect())),
            ]),
        ),
        (
            "inputs",
            obj(vec![
                ("p", num(P)),
                ("f_text_from_RESULTS_md", st(&fstr)),
                ("f_low_to_high", arr(&f_c)),
                ("X_text_from_RESULTS_md", st(&xstr)),
                ("X_monomials_coef_degx_degy_degz", monos_json(&x_m)),
                ("f_equals_dispatch", jb(f_match)),
                ("X_equals_dispatch", jb(x_match)),
                ("f_squarefree_over_F47", jb(f_sqfree)),
                (
                    "X_smoothness",
                    obj(vec![
                        ("argument", st("every singular point of a plane quartic over F_p is F_{p^k}-rational for some k <= 4 (absolutely irreducible: <= 3 singular points; reducible: Frobenius orbits on component intersections have size <= 4; non-reduced: the multiple locus has F_p- or F_{p^2}-points); so no singular point in P^2(F_{p^k}) for k = 1..4 implies X smooth")),
                        ("search", st("fibres of the projection from [1:0:0]; candidates = F_q-roots of gcd(h, h'); singular iff G = G_x = G_y = G_z = 0")),
                        (
                            "per_k_flagged_fibres_candidate_roots_singular_points",
                            J::Arr(x_sing.iter().enumerate().map(|(i, s)| obj(vec![("k", num(i + 1)), ("flagged_fibres", num(s[0])), ("candidate_roots", num(s[1])), ("singular_points", num(s[2]))])).collect()),
                        ),
                        ("positive_control", st("X with the z^4, x z^3, y z^3 coefficients set to 0 (singular at [0:0:1])")),
                        (
                            "positive_control_per_k",
                            J::Arr(x_sing_pos.iter().enumerate().map(|(i, s)| obj(vec![("k", num(i + 1)), ("flagged_fibres", num(s[0])), ("candidate_roots", num(s[1])), ("singular_points", num(s[2]))])).collect()),
                        ),
                        ("smooth", jb(x_sing.len() == 4 && x_sing.iter().all(|s| s[2] == 0))),
                    ]),
                ),
            ]),
        ),
        (
            "method",
            obj(vec![
                ("field", st("F_47[t]/(m), m lexicographically LAST monic irreducible; elements as discrete logs to a primitive element (Zech-log arithmetic); exp table checked bijective onto F_q^*")),
                ("C_method_A", st("square-count table sq[v] = #{y: y^2 = v} by squaring every y; N = 1 + sum_x sq[f(x)] (f(x) by Horner in Zech arithmetic)")),
                ("C_method_B", st("parity of log_g f(x); f(x) by packed-digit (SWAR) sums of exp-table terms, no Zech table")),
                ("X_method_A", st("projection from [1:0:0] (G(1,0,0) != 0): fibres over [y0:1], y0 in F_q, and [1:0]; distinct roots in x = deg gcd(h, x^q - x mod h)")),
                ("X_method_B", st("exhaustive: every affine (x, y), outer x inner y, packed-digit sums, no Zech table; plus [1:y:0] for all y and [0:1:0]")),
                ("differs_from_producer", st("producer (per dispatch): lexicographically FIRST irreducible with nonzero constant term; Euler criterion for C; x-fibres with deg gcd(G, y^q - y) plus z = 0 points for X")),
            ]),
        ),
        ("fields", J::Arr(fields_j)),
        (
            "C",
            obj(vec![
                ("counts_method_A", kmap(&c_a)),
                ("counts_method_B", kmap(&c_b)),
                ("frobenius", frob_json(&fc)),
            ]),
        ),
        (
            "X",
            obj(vec![
                ("counts_method_A", kmap(&x_a)),
                ("counts_method_B", J::Obj(x_b_all.iter().enumerate().map(|(i, x)| ((i + 1).to_string(), x.clone())).collect())),
                ("parts_method_A", J::Arr(x_a_parts)),
                ("parts_method_B", J::Arr(x_b_parts)),
                ("frobenius", frob_json(&fx)),
            ]),
        ),
        ("P_X_equals_P_J", jb(fc.charpoly == fx.charpoly)),
        (
            "producer_record",
            obj(vec![
                ("computed_C_counts", arr(&pc_c)),
                ("computed_X_counts", arr(&pc_x)),
                ("lab_X_counts", arr(&lab_x)),
                ("lab_P_J", arr(&lab_pj)),
                ("lab_J_order", num(lab_j)),
                ("computed_J_order", num(pc_j)),
                ("computed_J_order_prime", jb(pc_jprime)),
                ("json_checks", J::Obj(pj_checks.iter().map(|(k, v)| (k.clone(), jb(*v))).collect())),
                ("log_CHECKS_line", J::Obj(log_checks.iter().map(|(k, v)| (k.clone(), jb(*v))).collect())),
                ("json_vs_log_mismatched_keys", J::Arr(mism.iter().map(|s| st(s)).collect())),
                ("json_wall_seconds", J::Num(pj_wall.clone())),
                ("log_wrote_line", st(&log_wall)),
            ]),
        ),
        (
            "checks",
            J::Arr(checks.iter().map(|c| obj(vec![("name", st(&c.name)), ("ok", jb(c.ok)), ("detail", st(&c.detail))])).collect()),
        ),
        ("supplementary", J::Obj(supp)),
        (
            "negative_controls",
            J::Arr(vec![
                ctl_json("C_prime", "f constant coefficient 33 -> 34", &cc_a, &cc_b_opt, &c_a, &fcc, vec![("f_prime_squarefree_over_F47", jb(fp_squarefree(&f_ctl)))]),
                ctl_json("X_prime", "X coefficient of y^4 8 -> 9", &xc_a, &xc_b, &x_a, &fxc, vec![]),
            ]),
        ),
        ("timings_seconds", J::Obj({
            let mut t = timing;
            t.push(("total_run".into(), secs(t_all.elapsed().as_secs_f64())));
            t
        })),
    ]);
    let mut s = String::new();
    ser(&doc, 0, &mut s);
    s.push('\n');
    std::fs::write(&out, s).unwrap_or_else(|e| panic!("cannot write {out}: {e}"));
    println!("wrote {out}");
}
