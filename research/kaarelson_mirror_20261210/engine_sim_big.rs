// Iteration 39: native engine evaluation at the mirror sizes — the gate-level
// Sim path on the bignum field layer mod 2^M+1 (T3 obligation 1, H1 gap at
// mirror sizes).
//
// Extends the small-size gate-level Sim (iteration 36, u64 at mod 4097) to
// the mirror sizes (M in {72, 80, 96, 288, 1056}, up to 17 limbs) using the
// iteration-38 bignum field layer. The port is size-agnostic (limb counts are
// dynamic); this file cross-checks at L=64 (M=72) first, then the larger
// mirror sizes.
//
// Structure (netlib.py Sim, lines 170-253), all field ops mod 2^M+1:
//   digits(v, d, nd) per variable (bignum witness values);
//   fa_msg(dg, r, k1) = sum_{i1<h} dg[r+A1*i1]*om(A1*i1*k1) mod M;
//   mid_out: Xh[v][k2] = sum_r om(r*(k1+A2*k2))*Y[v][r]; C[k2] = kh[k] +
//     sum sg*Xh[u][k2]*Xh[v][k2] + sum sg*Xh[v][k2]*cl[v][k]; Zp[j0] =
//     sum_{k2} C[k2]*om(-j0*A2*k2);
//   ib_out(Zp, j) = Tinv * sum_{k1} om(-j*k1)*Zp[k1][j%A1];
//   carry_ok(cs): two's-complement signed chain t = signed(c)+u, t % 2^d,
//     u = t >> d (arithmetic), return u == 0;
//   gadget_accept / accept (prefix_ok + chains + all gadgets).
//
// The gadget constants are bignums (konst = -b + O*p ~ 2^{2L} at mirror
// sizes); dft_const on them was cross-checked in iteration 38 (DFT 5/5 at
// L=16384). The witness values come from the reference dump (witness_dump.py)
// — the native witness computation mod p (bignum) is the next increment.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 engine_sim_big.rs -o engine_sim_big && ./engine_sim_big <witness_dump>

use std::collections::BTreeMap;

// ---- bignum field layer mod 2^M+1 (iteration 38, copied) ----

fn cmp_limbs(a: &[u64], b: &[u64]) -> std::cmp::Ordering {
    let na = a.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
    let nb = b.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
    for i in (0..na.max(nb)).rev() {
        let x = if i < na { a[i] } else { 0 };
        let y = if i < nb { b[i] } else { 0 };
        match x.cmp(&y) { std::cmp::Ordering::Equal => continue, o => return o }
    }
    std::cmp::Ordering::Equal
}

fn sub_limbs(b: &[u64], a: &[u64]) -> Vec<u64> {
    let mut out = vec![0u64; b.len()];
    let mut borrow = 0u64;
    for i in 0..b.len() {
        let x = b[i] as i128;
        let y = if i < a.len() { a[i] as i128 } else { 0 };
        let mut d = x - y - borrow as i128;
        if d < 0 { d += 1i128 << 64; borrow = 1; } else { borrow = 0; }
        out[i] = d as u64;
    }
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

fn add_limbs(a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n + 1];
    let mut carry = 0u64;
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { 0 } as u128;
        let y = if i < b.len() { b[i] } else { 0 } as u128;
        let s = x + y + carry as u128;
        out[i] = s as u64;
        carry = (s >> 64) as u64;
    }
    out[n] = carry;
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

fn mul_limbs(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut carry = 0u128;
        for (j, &y) in b.iter().enumerate() {
            let cur = out[i + j] as u128 + (x as u128) * (y as u128) + carry;
            out[i + j] = cur as u64;
            carry = cur >> 64;
        }
        let mut k = i + b.len();
        while carry != 0 {
            let cur = out[k] as u128 + carry;
            out[k] = cur as u64;
            carry = cur >> 64;
            k += 1;
        }
    }
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

fn shr_limbs(a: &[u64], k: u64) -> Vec<u64> {
    let q = (k / 64) as usize;
    let r = (k % 64) as u32;
    let n = a.len();
    let mut out = vec![0u64; n.saturating_sub(q)];
    if r == 0 {
        for i in 0..out.len() { out[i] = a[i + q]; }
    } else {
        let inv = 64 - r;
        for i in 0..out.len() {
            let lo = a[i + q];
            let hi = if i + q + 1 < n { a[i + q + 1] } else { 0 };
            out[i] = (lo >> r) | (hi << inv);
        }
    }
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

fn mask_low(a: &[u64], k: u64) -> Vec<u64> {
    let q = (k / 64) as usize;
    let r = (k % 64) as u32;
    let mut out = a.iter().take(q).cloned().collect::<Vec<_>>();
    if r > 0 {
        let m = if r == 64 { u64::MAX } else { (1u64 << r) - 1 };
        if q < a.len() { out.push(a[q] & m); }
    }
    while out.len() > 1 && *out.last().unwrap() == 0 { out.pop(); }
    out
}

#[derive(Clone)]
struct Field {
    m_bits: u64,
    n_limbs: usize,
    mod_: Vec<u64>,
    two_pow_m: Vec<u64>,
    half: Vec<u64>, // 2^{M-1}
}

impl Field {
    fn new(m_bits: u64) -> Field {
        let n = ((m_bits + 63) / 64) as usize;
        let mut two_pow_m = vec![0u64; n + 1];
        let q = (m_bits / 64) as usize;
        let r = (m_bits % 64) as u32;
        if r == 0 { two_pow_m[q] = 1; } else { two_pow_m[q] = 1u64 << r; }
        while two_pow_m.len() > 1 && *two_pow_m.last().unwrap() == 0 { two_pow_m.pop(); }
        let mod_ = add_limbs(&two_pow_m, &[1]);
        let half = shr_limbs(&two_pow_m, 1); // 2^{M-1}
        Field { m_bits, n_limbs: n, mod_, two_pow_m, half }
    }
    fn add(&self, x: &[u64], y: &[u64]) -> Vec<u64> {
        let mut r = add_limbs(x, y);
        for _ in 0..2 {
            if cmp_limbs(&r, &self.mod_) == std::cmp::Ordering::Less { break; }
            r = sub_limbs(&r, &self.mod_);
        }
        r
    }
    fn neg(&self, x: &[u64]) -> Vec<u64> {
        if x.iter().all(|&v| v == 0) { return vec![0]; }
        sub_limbs(&self.mod_, x)
    }
    fn sub(&self, x: &[u64], y: &[u64]) -> Vec<u64> { self.add(x, &self.neg(y)) }
    fn mul(&self, x: &[u64], y: &[u64]) -> Vec<u64> {
        let p = mul_limbs(x, y);
        let lo = mask_low(&p, self.m_bits);
        let hi = shr_limbs(&p, self.m_bits);
        match cmp_limbs(&lo, &hi) {
            std::cmp::Ordering::Less => {
                let d = sub_limbs(&hi, &lo);
                sub_limbs(&self.mod_, &d)
            }
            _ => sub_limbs(&lo, &hi),
        }
    }
    fn pow(&self, x: &[u64], e: u64) -> Vec<u64> {
        let mut r = vec![1];
        let mut b = x.to_vec();
        let mut ee = e;
        while ee > 0 {
            if ee & 1 == 1 { r = self.mul(&r, &b); }
            b = self.mul(&b, &b);
            ee >>= 1;
        }
        r
    }
}

fn from_hex(hex: &str) -> Vec<u64> {
    let hex = hex.trim();
    if hex.is_empty() { return vec![0]; }
    let pad = (16 - hex.len() % 16) % 16;
    let padded = "0".repeat(pad) + hex;
    let bytes = padded.as_bytes();
    let mut limbs: Vec<u64> = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let mut v = 0u64;
        for j in 0..16 {
            let c = bytes[i + j];
            let d = if c.is_ascii_digit() { (c - b'0') as u64 }
                    else { (c.to_ascii_lowercase() as u64) - b'a' as u64 + 10 };
            v = (v << 4) | d;
        }
        limbs.push(v);
        i += 16;
    }
    limbs.reverse();
    while limbs.len() > 1 && *limbs.last().unwrap() == 0 { limbs.pop(); }
    limbs
}

fn to_hex(x: &[u64]) -> String {
    let mut s = String::new();
    for &l in x.iter().rev() { s.push_str(&format!("{:016x}", l)); }
    let t = s.trim_start_matches('0');
    if t.is_empty() { "0".to_string() } else { t.to_string() }
}

fn digits(v: &[u64], d: u64, n: u64) -> Vec<Vec<u64>> {
    let mut out = Vec::with_capacity(n as usize);
    let mut cur = v.to_vec();
    for _ in 0..n {
        out.push(mask_low(&cur, d));
        cur = shr_limbs(&cur, d);
    }
    out
}

// ---- carry_ok (i128 path, valid when M < 126) ----
//
// The carry chain (netlib.py Sim.carry_ok): u = 0; for each IB output c:
// t = signed(c) + u; if t % 2^d != 0 reject; u = t >> d (arithmetic); return
// u == 0. At the L=64 mirror size (M=72) the field elements and the carry fit
// in i128 (2^72 < 2^127), so the chain runs in i128. The bignum signed
// carry_ok for the larger mirror sizes (M up to 1056) is the next increment.

// ---- bignum signed carry chain (valid for all M; replaces the i128 path
// for M >= 126, but used for all M so one path is cross-checked at every
// size). Two's-complement in a fixed limb width n = ceil((M+64)/64): the
// carry chain values (|signed(c)| <= 2^{M-1}, |u| <= 2^{M-1}, |t| <= 2^M)
// all fit in n limbs.

/// signed(c) for a field element c in [0, mod): c if c < 2^{M-1} else c - mod,
/// as a two's-complement n-limb value.
fn signed_repr(f: &Field, c: &[u64], n: usize) -> Vec<u64> {
    if cmp_limbs(c, &f.half) == std::cmp::Ordering::Less {
        let mut out = vec![0u64; n];
        for i in 0..c.len().min(n) { out[i] = c[i]; }
        out
    } else {
        // -(mod - c): two's complement of (mod - c) in n limbs
        let d = sub_limbs(&f.mod_, c);
        let mut out = vec![u64::MAX; n];
        for i in 0..d.len().min(n) { out[i] = !d[i]; }
        let mut carry = 1u64;
        for i in 0..n {
            let s = out[i] as u128 + carry as u128;
            out[i] = s as u64;
            carry = (s >> 64) as u64;
            if carry == 0 { break; }
        }
        out
    }
}

/// Two's-complement addition in n limbs (carry out of the top discarded;
/// the values fit).
fn add_n(a: &[u64], b: &[u64], n: usize) -> Vec<u64> {
    let mut out = vec![0u64; n];
    let mut carry = 0u64;
    for i in 0..n {
        let s = a[i] as u128 + b[i] as u128 + carry as u128;
        out[i] = s as u64;
        carry = (s >> 64) as u64;
    }
    out
}

/// Arithmetic right shift by k bits of a two's-complement n-limb value
/// (sign-extending).
fn ashr_n(t: &[u64], k: u64, n: usize) -> Vec<u64> {
    let negative = t[n - 1] >> 63 == 1;
    let q = (k / 64) as usize;
    let r = (k % 64) as u32;
    let mut out = vec![0u64; n];
    if r == 0 {
        for i in 0..n { out[i] = if i + q < n { t[i + q] } else { 0 }; }
    } else {
        let inv = 64 - r;
        for i in 0..n {
            let lo = if i + q < n { t[i + q] } else { 0 };
            let hi = if i + q + 1 < n { t[i + q + 1] } else { 0 };
            out[i] = (lo >> r) | (hi << inv);
        }
    }
    if negative {
        if k >= (n as u64) * 64 {
            out = vec![u64::MAX; n];
        } else {
            let full = (k / 64) as usize;
            let rem = (k % 64) as u32;
            for i in 0..full.min(n) { out[n - 1 - i] |= u64::MAX; }
            if rem > 0 && full < n { out[n - 1 - full] |= u64::MAX << (64 - rem); }
        }
    }
    out
}

fn is_zero_n(x: &[u64]) -> bool { x.iter().all(|&v| v == 0) }

/// The bignum carry chain (netlib.py Sim.carry_ok): u = 0; for each IB
/// output c: t = signed(c) + u; if t % 2^d != 0 reject; u = t >> d
/// (arithmetic); return u == 0. t % 2^d is the low d bits of the
/// two's-complement t (equals Python's non-negative t % 2^d).
fn carry_ok_big(f: &Field, cs: &[Vec<u64>], d: u64) -> bool {
    let n = ((f.m_bits + 64 + 63) / 64) as usize;
    let mut u = vec![0u64; n];
    for c in cs {
        let sc = signed_repr(f, c, n);
        let t = add_n(&sc, &u, n);
        if !is_zero_n(&mask_low(&t, d)) { return false; }
        u = ashr_n(&t, d, n);
    }
    is_zero_n(&u)
}

fn limbs_to_u128(x: &[u64]) -> u128 {
    let mut v = 0u128;
    for (i, &l) in x.iter().enumerate().take(2) { v |= (l as u128) << (64 * i); }
    v
}

fn carry_ok_i128(f: &Field, cs: &[Vec<u64>], d: u64) -> bool {
    assert!(f.m_bits < 126, "carry_ok_i128 requires M < 126 (got {})", f.m_bits);
    let mod128 = limbs_to_u128(&f.mod_);
    let half128 = limbs_to_u128(&f.half);
    let mut u: i128 = 0;
    for c in cs {
        let cu = limbs_to_u128(c);
        let sc: i128 = if cu < half128 { cu as i128 } else { cu as i128 - mod128 as i128 };
        let t = sc + u;
        if t % (1i128 << d) != 0 { return false; }
        u = t >> d; // arithmetic shift (i128 native, sign-extending)
    }
    u == 0
}

// ---- the gate-level Sim ----

#[derive(Clone)]
struct Gad {
    name: String,
    bil: Vec<(i64, String, String)>,
    lin: Vec<(i64, String, Vec<u64>)>, // cnum as a bignum field element (reduced)
    kh: Vec<Vec<u64>>,                 // dft_const(const): T field elements
    cl: Vec<(i64, String, Vec<Vec<u64>>)>, // per linear term: T field elements
}

fn dft_const(f: &Field, c: &[u64], d: u64, t: u64, om: &[Vec<u64>]) -> Vec<Vec<u64>> {
    // c is a non-negative bignum (< 2^{d*t}); dg = digits(|c|, d, t);
    // kh[k] = sum_i dg[i]*om(i*k) mod M
    let dg = digits(c, d, t);
    (0..t).map(|k| {
        let mut sum = vec![0u64];
        for i in 0..t {
            let term = f.mul(&dg[i as usize], &om[((i * k) % t) as usize]);
            sum = f.add(&sum, &term);
        }
        sum
    }).collect()
}

fn fa_msg(f: &Field, om: &[Vec<u64>], a1: u64, h: u64, dg: &[Vec<u64>], r: u64, k1: u64) -> Vec<u64> {
    let mut sum = vec![0u64];
    for i1 in 0..h {
        let i = r + a1 * i1;
        if (i as usize) < dg.len() {
            let o = &om[((a1 * i1 * k1) as usize % om.len())];
            let term = f.mul(&dg[i as usize], o);
            sum = f.add(&sum, &term);
        }
    }
    sum
}

fn mid_out(f: &Field, om: &[Vec<u64>], g: &Gad, y: &BTreeMap<String, Vec<Vec<u64>>>,
           k1: u64, a1: u64, a2: u64) -> Vec<Vec<u64>> {
    // Xh[v][k2] = sum_r om(r*(k1+A2*k2))*Y[v][r] mod M
    let mut xh: BTreeMap<String, Vec<Vec<u64>>> = BTreeMap::new();
    for (v, yv) in y {
        let mut row = Vec::with_capacity(a1 as usize);
        for k2 in 0..a1 {
            let mut s = vec![0u64];
            for r in 0..a1 {
                let o = &om[((r * (k1 + a2 * k2)) as usize % om.len())];
                let term = f.mul(o, &yv[r as usize]);
                s = f.add(&s, &term);
            }
            row.push(s);
        }
        xh.insert(v.clone(), row);
    }
    // C[k2] = kh[k1+A2*k2] + sum sg*Xh[u][k2]*Xh[v][k2] + sum sg*Xh[v][k2]*cl[v][k1+A2*k2]
    let mut c = Vec::with_capacity(a1 as usize);
    for k2 in 0..a1 {
        let k = k1 + a2 * k2;
        let mut s = g.kh[k as usize].clone();
        for (sg, u, v) in &g.bil {
            let term = f.mul(&xh[u][k2 as usize], &xh[v][k2 as usize]);
            s = if *sg < 0 { f.sub(&s, &term) } else { f.add(&s, &term) };
        }
        for (sg, v, ch) in &g.cl {
            let term = f.mul(&xh[v][k2 as usize], &ch[k as usize]);
            s = if *sg < 0 { f.sub(&s, &term) } else { f.add(&s, &term) };
        }
        c.push(s);
    }
    // Zp[j0] = sum_{k2} C[k2]*om(-j0*A2*k2) mod M
    (0..a1).map(|j0| {
        let mut s = vec![0u64];
        for k2 in 0..a1 {
            let e = ((a2 * k2).wrapping_mul(j0)) ; // -j0*a2*k2 mod T handled by om table index
            let _ = e;
            let idx = (((-(j0 as i64)) * (a2 as i64) * (k2 as i64)) % (om.len() as i64));
            let idx = ((idx % (om.len() as i64)) + (om.len() as i64)) % (om.len() as i64);
            let term = f.mul(&c[k2 as usize], &om[idx as usize]);
            s = f.add(&s, &term);
        }
        s
    }).collect()
}

fn ib_out(f: &Field, om: &[Vec<u64>], zp: &[Vec<Vec<u64>>], j: u64, a1: u64, a2: u64, tinv: &[u64]) -> Vec<u64> {
    let mut s = vec![0u64];
    for k1 in 0..a2 {
        let idx = ((-(j as i64) * (k1 as i64)) % (om.len() as i64));
        let idx = ((idx % (om.len() as i64)) + (om.len() as i64)) % (om.len() as i64);
        let term = f.mul(&om[idx as usize], &zp[k1 as usize][(j % a1) as usize]);
        s = f.add(&s, &term);
    }
    f.mul(tinv, &s)
}


fn gadget_accept(f: &Field, om: &[Vec<u64>], g: &Gad, vals: &BTreeMap<String, Vec<u64>>,
                 nd_map: &BTreeMap<String, u64>, d: u64, a1: u64, a2: u64, t: u64,
                 tinv: &[u64]) -> bool {
    let dg: BTreeMap<String, Vec<Vec<u64>>> = vals.iter()
        .filter(|(k, _)| g.vars_of().contains(k))
        .map(|(k, v)| (k.clone(), digits(v, d, *nd_map.get(k).unwrap_or(&1))))
        .collect();
    let mut zp: Vec<Vec<Vec<u64>>> = Vec::with_capacity(a2 as usize);
    for k1 in 0..a2 {
        let mut y: BTreeMap<String, Vec<Vec<u64>>> = BTreeMap::new();
        for v in g.vars_of() {
            let yv: Vec<Vec<u64>> = (0..a1).map(|r| fa_msg(f, om, a1, h_of(f, d, t), &dg[&v], r, k1)).collect();
            y.insert(v.clone(), yv);
        }
        zp.push(mid_out(f, om, g, &y, k1, a1, a2));
    }
    let cs: Vec<Vec<u64>> = (0..t).map(|j| ib_out(f, om, &zp, j, a1, a2, tinv)).collect();
    carry_ok_big(f, &cs, d)
}

fn h_of(f: &Field, d: u64, t: u64) -> u64 {
    // h = D / A1; D = t/2; A1 = 2^cdiv(log2(t),2)
    let dd = t / 2;
    let lg = (t as f64).log2().ceil() as u64;
    let a1 = 1u64 << ((lg + 1) / 2);
    dd / a1
}

impl Gad {
    fn vars_of(&self) -> Vec<String> {
        let mut vs: Vec<String> = Vec::new();
        for (_, u, v) in &self.bil {
            for z in [u, v] { if !vs.contains(z) { vs.push(z.clone()); } }
        }
        for (_, v, _) in &self.cl { if !vs.contains(v) { vs.push(v.clone()); } }
        vs
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: engine_sim_big <witness_dump>");
        std::process::exit(2);
    }
    // Dump format (witness_dump.py), blocks separated by lines of "#":
    //   CONFIG <L> <m> <D> <M> <d> <tinv_hex>
    //   GADGET <name> <konst_hex> <nbil> (<sg> <u> <v>)* <nlin> (<sg> <var> <cnum_hex>)*
    //   VAR <name> <nd> <val_hex>
    //   ACCEPT <true|false>
    let content = std::fs::read_to_string(&args[1]).expect("read dump");
    let mut n_configs = 0u64;
    let mut n_cases = 0u64;
    let mut n_match = 0u64;
    let mut n_mismatch = 0u64;
    for block in content.split("\n#\n") {
        let lines: Vec<&str> = block.lines().filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
        if lines.is_empty() { continue; }
        let mut cfg: Option<(u64, u64, u64, u64, u64, Vec<u64>)> = None;
        let mut gadget_defs: Vec<(String, Vec<u64>, Vec<(i64, String, String)>, Vec<(i64, String, Vec<u64>)>)> = Vec::new();
        let mut vars: BTreeMap<String, (u64, Vec<u64>)> = BTreeMap::new();
        let mut expected: Option<bool> = None;
        for l in &lines {
            let toks: Vec<&str> = l.split_whitespace().collect();
            match toks[0] {
                "CONFIG" => {
                    let L: u64 = toks[1].parse().unwrap();
                    let m: u64 = toks[2].parse().unwrap();
                    let D: u64 = toks[3].parse().unwrap();
                    let M: u64 = toks[4].parse().unwrap();
                    let d: u64 = toks[5].parse().unwrap();
                    let tinv = from_hex(toks[6]);
                    cfg = Some((L, m, D, M, d, tinv));
                }
                "GADGET" => {
                    let name = toks[1].to_string();
                    let konst = from_hex(toks[2]);
                    let nbil: u64 = toks[3].parse().unwrap();
                    let mut bil = Vec::new();
                    let mut idx = 4;
                    for _ in 0..nbil {
                        let sg: i64 = toks[idx].parse().unwrap();
                        bil.push((sg, toks[idx+1].to_string(), toks[idx+2].to_string()));
                        idx += 3;
                    }
                    let nlin: u64 = toks[idx].parse().unwrap();
                    idx += 1;
                    let mut lin = Vec::new();
                    for _ in 0..nlin {
                        let sg: i64 = toks[idx].parse().unwrap();
                        lin.push((sg, toks[idx+1].to_string(), from_hex(toks[idx+2])));
                        idx += 3;
                    }
                    gadget_defs.push((name, konst, bil, lin));
                }
                "VAR" => {
                    let name = toks[1].to_string();
                    let nd: u64 = toks[2].parse().unwrap();
                    let val = from_hex(toks[3]);
                    vars.insert(name, (nd, val));
                }
                "ACCEPT" => { expected = Some(toks[1] == "true"); }
                _ => {}
            }
        }
        let (L, m, D, M, d, tinv) = match cfg { Some(c) => c, None => continue };
        let f = Field::new(M);
        let t = 2 * D;
        let lg = (t as f64).log2().ceil() as u64;
        let a1 = 1u64 << ((lg + 1) / 2);
        let a2 = t / a1;
        let wexp = M / D;
        let om: Vec<Vec<u64>> = (0..t).map(|e| f.pow(&vec![2u64], wexp * e)).collect();
        // Build the gadgets with prepared DFT constants.
        let mut gadgets: Vec<Gad> = Vec::new();
        for (name, konst, bil, lin) in &gadget_defs {
            let kh = dft_const(&f, konst, d, t, &om);
            let cl: Vec<(i64, String, Vec<Vec<u64>>)> = lin.iter()
                .map(|(sg, v, cnum)| (*sg, v.clone(), dft_const(&f, cnum, d, t, &om)))
                .collect();
            gadgets.push(Gad { name: name.clone(), bil: bil.clone(), lin: Vec::new(), kh, cl });
        }
        // Witness values as field elements (reduced mod M — the reference's
        // witness values are < 2^{d*nd}; for the DFT path they are used as
        // digits, so reduce each variable's value to its digit chunks).
        let nd_map: BTreeMap<String, u64> = vars.iter().map(|(k, (nd, _))| (k.clone(), *nd)).collect();
        let vals_f: BTreeMap<String, Vec<u64>> = vars.iter()
            .map(|(k, (_, v))| (k.clone(), v.clone())).collect();
        // Run all gadget_accepts; the overall accept = AND (chains/prefix pass
        // for the dumped valid decompositions; perturbations fail one gadget).
        let mut overall = true;
        for g in &gadgets {
            let ok = gadget_accept(&f, &om, g, &vals_f, &nd_map, d, a1, a2, t, &tinv);
            if !ok { overall = false; }
        }
        n_configs += 1;
        if let Some(exp) = expected {
            n_cases += 1;
            if overall == exp { n_match += 1; }
            else {
                n_mismatch += 1;
                eprintln!("MISMATCH L={} m={} D={} M={}: native={} expected={}", L, m, D, M, overall, exp);
            }
        }
    }
    println!("engine_sim_big: {} configs, {} cases, {} match, {} mismatch",
             n_configs, n_cases, n_match, n_mismatch);
    if n_mismatch > 0 { std::process::exit(1); }
}
