// Iteration 41: native witness computation mod p — the bignum arithmetic mod
// p (the obligation-3 acceptance-rate enabler) + the native Spec.witness.
//
// The witness computation (netlib.py Spec.witness, lines 137-168) needs
// bignum arithmetic mod p (p up to 2^16384 at the mirror sizes, 257 limbs):
//   - integer products (u = x^2, qc/q0-q3 numerators, up to ~p^3);
//   - exact division by p (all the q-quotients and qc have numerators
//     divisible by p — on-curve / chord / sum identities);
//   - general modulo (dx = (bx-ax) % p, sx, sy — Python semantics, result in
//     [0, p));
//   - modular inverse (w = dx^{-1} mod p, extended Euclid).
//
// Represented as sign-magnitude bignums (SB); unsigned long division is
// binary shift-subtract (O(bits*N), correct at the cross-check sizes; the
// mirror-size acceptance-rate run will want a faster divisor, named).
//
// Cross-checks:
//   1. library ops (mul, exact div, mod, modinv) vs Python on random values;
//   2. the native witness vs the reference Spec.witness on dumped tuples
//      (valid decompositions accepted, dx=0 / range-failure rejected).
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 engine_witness_big.rs -o engine_witness_big && ./engine_witness_big <testvectors>

use std::collections::BTreeMap;

// ---- unsigned limb helpers (little-endian u64) ----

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

fn sub_limbs(b: &[u64], a: &[u64]) -> Vec<u64> { // b - a, assumes b >= a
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
    if a.iter().all(|&v| v == 0) || b.iter().all(|&v| v == 0) { return vec![0]; }
    let mut out = vec![0u64; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 { continue; }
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


/// Unsigned long division a // b, a % b (truncation), binary shift-subtract
/// with an IN-PLACE remainder (iteration 43: eliminates the per-bit Vec
/// allocation of the first version — the shift and subtract write into a
/// fixed buffer, so the per-division cost is O(bits * N) limb ops with no
/// allocation).
fn divmod_unsigned(a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
    if b.iter().all(|&v| v == 0) { panic!("division by zero"); }
    if cmp_limbs(a, b) == std::cmp::Ordering::Less {
        return (vec![0], a.to_vec());
    }
    // highest set bit of a
    let mut high: i64 = -1;
    for i in (0..a.len()).rev() {
        if a[i] != 0 {
            high = i as i64 * 64 + 63 - a[i].leading_zeros() as i64;
            break;
        }
    }
    if high < 0 { return (vec![0], vec![0]); }
    let mut quot = vec![0u64; ((high / 64) as usize) + 1];
    // in-place remainder buffer: rem < 2b <= 2^{64*(b.len()+1)} after the
    // shift, so b.len()+1 limbs suffice; allocate a.len()+1 for margin.
    let mut rem = vec![0u64; a.len() + 1];
    for i in (0..=high).rev() {
        // rem = (rem << 1) | bit_i, in place
        let bit = (a[(i / 64) as usize] >> (i % 64)) & 1;
        let mut cin = bit;
        for j in 0..rem.len() {
            let new_carry = rem[j] >> 63;
            rem[j] = (rem[j] << 1) | cin;
            cin = new_carry;
        }
        if cmp_limbs(&rem, b) != std::cmp::Ordering::Less {
            // rem -= b, in place
            let mut borrow = 0u64;
            for j in 0..rem.len() {
                let x = rem[j] as i128;
                let y = if j < b.len() { b[j] as i128 } else { 0 };
                let mut d = x - y - borrow as i128;
                if d < 0 { d += 1i128 << 64; borrow = 1; } else { borrow = 0; }
                rem[j] = d as u64;
            }
            quot[(i / 64) as usize] |= 1u64 << (i % 64);
        }
    }
    while quot.len() > 1 && *quot.last().unwrap() == 0 { quot.pop(); }
    while rem.len() > 1 && *rem.last().unwrap() == 0 { rem.pop(); }
    (quot, rem)
}

// ---- signed bignum (sign-magnitude) ----

#[derive(Clone, Debug)]
struct SB { neg: bool, mag: Vec<u64> }

impl SB {
    fn zero() -> SB { SB { neg: false, mag: vec![0] } }
    fn from_u64(v: u64) -> SB { SB { neg: false, mag: vec![v] } }
    fn is_zero(&self) -> bool { self.mag.iter().all(|&v| v == 0) }
    fn neg(&self) -> SB {
        if self.is_zero() { SB::zero() } else { SB { neg: !self.neg, mag: self.mag.clone() } }
    }
    fn add(&self, o: &SB) -> SB {
        if self.neg == o.neg {
            SB { neg: self.neg, mag: add_limbs(&self.mag, &o.mag) }
        } else {
            match cmp_limbs(&self.mag, &o.mag) {
                std::cmp::Ordering::Equal => SB::zero(),
                std::cmp::Ordering::Greater => SB { neg: self.neg, mag: sub_limbs(&self.mag, &o.mag) },
                _ => SB { neg: o.neg, mag: sub_limbs(&o.mag, &self.mag) },
            }
        }
    }
    fn sub(&self, o: &SB) -> SB { self.add(&o.neg()) }
    fn mul(&self, o: &SB) -> SB {
        if self.is_zero() || o.is_zero() { SB::zero() }
        else { SB { neg: self.neg != o.neg, mag: mul_limbs(&self.mag, &o.mag) } }
    }
    /// Exact division by a positive p (self.mag divisible by p.mag).
    fn div_exact(&self, p: &SB) -> SB {
        let (q, r) = divmod_unsigned(&self.mag, &p.mag);
        debug_assert!(r.iter().all(|&v| v == 0), "division not exact");
        if q.iter().all(|&v| v == 0) { SB::zero() }
        else { SB { neg: self.neg, mag: q } }
    }
    /// Python modulo by a positive p: result in [0, p).
    fn mod_python(&self, p: &SB) -> SB {
        let (_, r) = divmod_unsigned(&self.mag, &p.mag);
        if r.iter().all(|&v| v == 0) { return SB::zero(); }
        if !self.neg {
            SB { neg: false, mag: r }
        } else {
            // a < 0: a % p = (p - r) % p
            let pmt = sub_limbs(&p.mag, &r);
            if pmt.iter().all(|&v| v == 0) { SB::zero() } else { SB { neg: false, mag: pmt } }
        }
    }
}

/// Clean extended Euclid with signed coefficient tracking.
fn modinv_sb(a: &SB, p: &SB) -> Option<SB> {
    if a.is_zero() { return None; }
    // a must be positive and in [1, p)
    if a.neg { return None; }
    let mut old_r = a.mag.clone();
    let mut r = p.mag.clone();
    let mut old_s: SB = SB::from_u64(1);
    let mut s: SB = SB::zero();
    while !r.iter().all(|&v| v == 0) {
        let (q, rem) = divmod_unsigned(&old_r, &r);
        let q_sb = SB { neg: false, mag: q };
        // old_r, r, old_s, s  <-  r, rem, s, old_s - q*s
        let new_s = old_s.sub(&q_sb.mul(&s));  // s_new = old_s - q*s
        old_r = r;
        r = rem;
        old_s = s;
        s = new_s;
    }
    // gcd = old_r (should be 1); old_s is the inverse coefficient
    if !(old_r.len() == 1 && old_r[0] == 1) { return None; }
    // reduce old_s mod p to [0, p)
    Some(old_s.mod_python(p))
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

fn sb_from_hex_signed(hex: &str) -> SB {
    // hex is non-negative magnitude (the dumper writes magnitudes; negatives
    // are not used for the inputs here)
    SB { neg: false, mag: from_hex(hex) }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: engine_witness_big <testvectors>");
        std::process::exit(2);
    }
    // Test-vector format (crosscheck_witness_big.py):
    //   LIB <op> <p_hex> <a_hex> <b_hex> <expected_hex>   (op in MUL, DIV, MOD, INV)
    //   WITNESS <p_hex> <a_hex> <b_hex> <m> <Rx_hex> <Ry_hex> <x0> <y0> ... <NONE|v1 v2 ...>
    //     (the WITNESS line lists the m point coordinates, then either NONE or
    //      the expected witness values as "name=hex" tokens in sorted order)
    let content = std::fs::read_to_string(&args[1]).expect("read test vectors");
    let mut n_lib = 0u64; let mut lib_ok = 0u64;
    let mut n_wit = 0u64; let mut wit_ok = 0u64;
    for line in content.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') { continue; }
        let toks: Vec<&str> = line.split_whitespace().collect();
        match toks[0] {
            "LIB" => {
                let op = toks[1];
                let p = sb_from_hex_signed(toks[2]);
                let a = sb_from_hex_signed(toks[3]);
                let b = sb_from_hex_signed(toks[4]);
                let exp = toks[5];
                let got = match op {
                    "MUL" => a.mul(&b),
                    "DIV" => a.div_exact(&p),
                    "MOD" => a.mod_python(&p),
                    "INV" => match modinv_sb(&a, &p) { Some(x) => x, None => SB::zero() },
                    _ => SB::zero(),
                };
                let got_hex = if got.neg { format!("-{}", to_hex(&got.mag)) } else { to_hex(&got.mag) };
                n_lib += 1;
                if got_hex == exp { lib_ok += 1; }
                else { eprintln!("LIB MISMATCH {} p={} a={} b={}: got {} expected {}", op, toks[2], toks[3], toks[4], got_hex, exp); }
            }
            "WITNESS" => {
                let p = sb_from_hex_signed(toks[1]);
                let a = sb_from_hex_signed(toks[2]);
                let b = sb_from_hex_signed(toks[3]);
                let m: u64 = toks[4].parse().unwrap();
                let d: u64 = toks[5].parse().unwrap();
                let rx = sb_from_hex_signed(toks[6]);
                let ry = sb_from_hex_signed(toks[7]);
                let mut tup: Vec<(SB, SB)> = Vec::new();
                for i in 0..m as usize {
                    let x = sb_from_hex_signed(toks[8 + 2*i]);
                    let y = sb_from_hex_signed(toks[9 + 2*i]);
                    tup.push((x, y));
                }
                let expected: Option<Vec<(String, String)>> = if toks[8 + 2*m as usize] == "NONE" {
                    None
                } else {
                    let mut v = Vec::new();
                    for tok in &toks[8 + 2*m as usize..] {
                        let mut parts = tok.split('=');
                        v.push((parts.next().unwrap().to_string(), parts.next().unwrap().to_string()));
                    }
                    Some(v)
                };
                let got = witness(&p, &a, &b, m, (&rx, &ry), d, &tup);
                n_wit += 1;
                let got_str = match &got {
                    None => "NONE".to_string(),
                    Some(vals) => {
                        let mut s = Vec::new();
                        for (k, v) in vals {
                            s.push(format!("{}={}", k, if v.neg { format!("-{}", to_hex(&v.mag)) } else { to_hex(&v.mag) }));
                        }
                        s.join(" ")
                    }
                };
                let exp_str = match &expected {
                    None => "NONE".to_string(),
                    Some(v) => v.iter().map(|(k, val)| format!("{}={}", k, val)).collect::<Vec<_>>().join(" "),
                };
                if got_str == exp_str { wit_ok += 1; }
                else { eprintln!("WITNESS MISMATCH p={}: got [{}] expected [{}]", toks[1], got_str, exp_str); }
            }
            _ => {}
        }
    }
    println!("engine_witness_big: LIB {}/{} match, WITNESS {}/{} match", lib_ok, n_lib, wit_ok, n_wit);
    if lib_ok != n_lib || wit_ok != n_wit { std::process::exit(1); }
}

/// Spec.witness (netlib.py lines 137-168), native. Returns None on dx == 0 or
/// range failure; otherwise the witness values (as SB, exact integers).
/// The per-variable digit counts nd = cdiv(bits, d) (netlib.py Spec:
/// x_i: ell, y_i: L, u_i: 2*ell, qc_i: L+2, w_k/lam_k: L, q0-q3: L+2,
/// sx_k/sy_k: L; L = p.bit_length(), ell = cdiv(L, m)).
fn var_nd_map(p: &SB, m: u64, d: u64) -> BTreeMap<String, u64> {
    let L = bit_length_sb(p);
    let ell = (L + m - 1) / m;
    let cdiv = |bits: u64| (bits + d - 1) / d;
    let mut nd: BTreeMap<String, u64> = BTreeMap::new();
    for i in 0..m {
        nd.insert(format!("x{}", i), cdiv(ell));
        nd.insert(format!("y{}", i), cdiv(L));
        nd.insert(format!("u{}", i), cdiv(2 * ell));
        nd.insert(format!("qc{}", i), cdiv(L + 2));
    }
    for k in 1..m {
        nd.insert(format!("w{}", k), cdiv(L));
        nd.insert(format!("lam{}", k), cdiv(L));
        for tt in 0..4 { nd.insert(format!("q{}_{}", tt, k), cdiv(L + 2)); }
        if k < m - 1 {
            nd.insert(format!("sx{}", k), cdiv(L));
            nd.insert(format!("sy{}", k), cdiv(L));
        }
    }
    nd
}

fn witness(p: &SB, a: &SB, b: &SB, m: u64, R: (&SB, &SB), d: u64,
           tup: &[(SB, SB)]) -> Option<BTreeMap<String, SB>> {
    let O = {
        // O = 2^{L+1}, L = p.bit_length()
        let l = bit_length_sb(p);
        pow2(l + 1)
    };
    let mut vals: BTreeMap<String, SB> = BTreeMap::new();
    for i in 0..m as usize {
        let (x, y) = (&tup[i].0, &tup[i].1);
        vals.insert(format!("x{}", i), x.clone());
        vals.insert(format!("y{}", i), y.clone());
        let u = x.mul(x);
        vals.insert(format!("u{}", i), u.clone());
        // qc = (y^2 - u*x - a*x - b) // p + O
        let num = y.mul(y).sub(&u.mul(x)).sub(&a.mul(x)).sub(b);
        let qc = num.div_exact(p).add(&O);
        vals.insert(format!("qc{}", i), qc);
    }
    let mut ax = tup[0].0.clone();
    let mut ay = tup[0].1.clone();
    for k in 1..m as usize {
        let (bx, by) = (&tup[k].0, &tup[k].1);
        let last = (k as u64) == m - 1;
        let dx = bx.sub(&ax).mod_python(p);
        if dx.is_zero() { return None; }
        let w = modinv_sb(&dx, p)?;
        let lam = by.sub(&ay).mul(&w).mod_python(p);
        vals.insert(format!("w{}", k), w.clone());
        vals.insert(format!("lam{}", k), lam.clone());
        // q0 = ((bx-ax)*w - 1) // p + O
        let q0 = bx.sub(&ax).mul(&w).sub(&SB::from_u64(1)).div_exact(p).add(&O);
        vals.insert(format!("q0_{}", k), q0);
        // q1 = (bx*lam - ax*lam - by + ay) // p + O
        let q1 = bx.mul(&lam).sub(&ax.mul(&lam)).sub(by).add(&ay).div_exact(p).add(&O);
        vals.insert(format!("q1_{}", k), q1);
        let sx = if last { R.0.clone() } else { lam.mul(&lam).sub(&ax).sub(bx).mod_python(p) };
        let q2 = lam.mul(&lam).sub(&ax).sub(bx).sub(&sx).div_exact(p).add(&O);
        vals.insert(format!("q2_{}", k), q2);
        let sy = if last { R.1.clone() } else { lam.mul(&ax.sub(&sx)).sub(&ay).mod_python(p) };
        let q3 = lam.mul(&ax).sub(&lam.mul(&sx)).sub(&sy).sub(&ay).div_exact(p).add(&O);
        vals.insert(format!("q3_{}", k), q3);
        if !last {
            vals.insert(format!("sx{}", k), sx.clone());
            vals.insert(format!("sy{}", k), sy.clone());
        }
        ax = sx;
        ay = sy;
    }
    // range check: 0 <= v < 2^{d*nd_v} (netlib.py Spec.witness tail)
    let nd = var_nd_map(p, m, d);
    for (name, v) in &vals {
        if v.neg { return None; }
        let ndv = *nd.get(name).unwrap_or(&1);
        let hi_bits = d * ndv;
        if hi_bits >= v.mag.len() as u64 * 64 {
            // v < 2^{d*nd} automatically if it fits in fewer bits
            continue;
        }
        // compare v.mag < 2^{hi_bits}
        let q = (hi_bits / 64) as usize;
        let r = (hi_bits % 64) as u32;
        // v.mag has more bits than hi_bits -> out of range
        let v_top = v.mag.len();
        if v_top > q + (if r > 0 { 1 } else { 0 }) { return None; }
        if r > 0 && v_top == q + 1 && (v.mag[q] >> r) != 0 { return None; }
    }
    Some(vals)
}

fn bit_length_sb(x: &SB) -> u64 {
    if x.is_zero() { return 0; }
    let n = x.mag.len();
    for i in (0..n).rev() {
        if x.mag[i] != 0 {
            return (i as u64) * 64 + (64 - x.mag[i].leading_zeros() as u64);
        }
    }
    0
}

fn pow2(k: u64) -> SB {
    if k >= 64 {
        let mut mag = vec![0u64; (k / 64) as usize + 1];
        mag[(k / 64) as usize] = 1u64 << (k % 64);
        SB { neg: false, mag }
    } else {
        SB::from_u64(1u64 << k)
    }
}
