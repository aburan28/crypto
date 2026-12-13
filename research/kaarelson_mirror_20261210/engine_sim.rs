// Iteration 36: native engine evaluation, increment 2 — the gate-level Sim
// path (computable-engine extraction, T3 obligation 1 H1 gap, increment 2).
//
// Ports netlib.py Sim.gadget_accept (the engine's actual evaluation path:
// FA -> MID -> IB -> CAR per gadget) at small sizes where the DFT field
// F_mod, mod = 2^M + 1, fits u32 (p=7,13: choose_par picks D=2, M=12,
// mod=4097). Cross-check: native gadget_accept ⟺ reference gadget_accept
// ⟺ (Gad.value == 0) on the test assignments (check_network.py's exhaustive
// gadget tests do the same triple check). The operation count per
// gadget_accept (FA/MID/IB/CAR) is the kappa anchor end-to-end: the measured
// source-step charge per gate unit, which the iteration-32 topology count
// (len(nodes)) and the iteration-33 TM2 envelope bound.
//
// Structure (netlib.py lines 170-253):
//   Par: d = cdiv(L+2,D), T = 2D, A1 = 2^cdiv(log2(T),2), A2 = T/A1,
//        h = D/A1, M = D*cdiv(cbound.bit_length()+2, D), mod = 2^M+1,
//        wexp = M//D, om(e) = 2^{wexp*e} mod M (e mod T), Tinv = T^{-1} mod M,
//        signed(r) = r if r < 2^{M-1} else r - mod.
//   digits(v, d, n) = [(v >> (d*i)) & (2^d - 1) for i in range(n)].
//   dft_const(c): dg = digits(|c|, d, T); kh[k] = sg * sum_i dg[i]*om(i*k) mod M.
//   fa_msg(dg, r, k1) = sum_{i1<h} dg[r + A1*i1] * om(A1*i1*k1) mod M.
//   mid_out(g, Y, k1): Xh[v][k2] = sum_r om(r*(k1+A2*k2))*Y[v][r] mod M;
//     C[k2] = kh[k1+A2*k2] + sum sg*Xh[u][k2]*Xh[v][k2] + sum sg*Xh[v][k2]*cl[v][k1+A2*k2] mod M;
//     Zp[k1][j0] = sum_{k2} C[k2]*om(-j0*A2*k2) mod M.
//   ib_out(Zp, j) = Tinv * sum_{k1} om(-j*k1)*Zp[k1][j%A1] mod M.
//   carry_ok(cs): u=0; for c: t = signed(c)+u; if t % 2^d: false; u = t >> d; return u==0.
//   gadget_accept(g, vals): dg per var; Zp[k1]=mid_out; cs[j]=ib_out; carry_ok(cs).
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 engine_sim.rs -o engine_sim && ./engine_sim

use std::collections::BTreeMap;

#[derive(Clone)]
struct Par {
    d: u64, D: u64, T: u64, A1: u64, A2: u64, h: u64,
    M: u64, mod_: u64, wexp: u64, om: Vec<u64>, Tinv: u64, half: u64,
}

fn cdiv(a: u64, b: u64) -> u64 { (a + b - 1) / b }

fn bit_length_u64(v: u64) -> u32 { 64 - v.leading_zeros() }

fn pow_mod(base: u64, exp: u64, m: u64) -> u64 {
    let mut r = 1u64 % m;
    let mut b = base % m;
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 { r = r * b % m; }
        b = b * b % m;
        e >>= 1;
    }
    r
}

/// choose_par at D=2 (verified: choose_par picks D=2 for L=3,4 — the small
/// test sizes). Returns the Par with mod = 2^M+1.
fn choose_par_small(L: u64) -> Par {
    let D = 2u64;
    let d = cdiv(L + 2, D);
    let T = 2 * D;
    let lg = (T as f64).log2().ceil() as u64; // log2(T), T a power of two
    let A1 = 1u64 << cdiv(lg, 2);
    let A2 = T / A1;
    let h = D / A1;
    // cbound = nterms*D*(2^d - 1)^2 + 2^d, nterms = 6
    let cbound = 6 * D * ((1u64 << d) - 1) * ((1u64 << d) - 1) + (1u64 << d);
    let M = D * cdiv((bit_length_u64(cbound) as u64) + 2, D);
    let mod_ = (1u64 << M) + 1;
    let wexp = M / D;
    let om: Vec<u64> = (0..T).map(|e| pow_mod(2, wexp * e, mod_)).collect();
    // Tinv = T^{-1} mod mod_ (extended Euclid)
    let Tinv = modinv_u64(T % mod_, mod_).expect("T invertible");
    let half = 1u64 << (M - 1);
    Par { d, D, T, A1, A2, h, M, mod_, wexp, om, Tinv, half }
}

fn modinv_u64(a: u64, m: u64) -> Option<u64> {
    let mut old_r = a as i128; let mut r = m as i128;
    let mut old_s = 1i128; let mut s = 0i128;
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r; old_r = r; r = t;
        let t = old_s - q * s; old_s = s; s = t;
    }
    if old_r != 1 { return None; }
    Some(old_s.rem_euclid(m as i128) as u64)
}

impl Par {
    fn om_e(&self, e: i64) -> u64 {
        // om(e mod T), Python semantics (non-negative)
        let e = ((e % (self.T as i64)) + self.T as i64) % (self.T as i64);
        self.om[e as usize]
    }
    fn signed(&self, r: u64) -> i64 {
        if r < self.half { r as i64 } else { r as i64 - self.mod_ as i64 }
    }
}

fn digits(v: u64, d: u64, n: u64) -> Vec<u64> {
    let mask = (1u64 << d) - 1;
    (0..n).map(|i| (v >> (d * i)) & mask).collect()
}

#[derive(Clone)]
struct Gad {
    name: String,
    bil: Vec<(i64, String, String)>,
    lin: Vec<(i64, String, i64)>, // cnum stored as signed; dft_const takes |c|
    konst: i64,
    // prepared DFT constants (gadget_prep)
    cl: Vec<(i64, String, Vec<u64>)>,
    kh: Vec<u64>,
}

fn dft_const(par: &Par, c: i64) -> Vec<u64> {
    let sg: i64 = if c < 0 { -1 } else { 1 };
    let dg = digits((c.unsigned_abs()) as u64, par.d, par.T);
    (0..par.T).map(|k| {
        let mut t: i128 = 0;
        for i in 0..par.T {
            t += (dg[i as usize] as i128) * (par.om_e((i as i64) * (k as i64)) as i128);
        }
        (((sg as i128) * t) % par.mod_ as i128).rem_euclid(par.mod_ as i128) as u64
    }).collect()
}

fn gadget_prep(g: &mut Gad, par: &Par) {
    if !g.cl.is_empty() { return; }
    g.cl = g.lin.iter().map(|&(sg, ref v, c)| (sg, v.clone(), dft_const(par, c))).collect();
    g.kh = dft_const(par, g.konst);
}

fn fa_msg(par: &Par, dg: &[u64], r: u64, k1: u64) -> u64 {
    let mut t: i128 = 0;
    for i1 in 0..par.h {
        let i = r + par.A1 * i1;
        if (i as usize) < dg.len() {
            t += (dg[i as usize] as i128) * (par.om_e((par.A1 as i64) * (i1 as i64) * (k1 as i64)) as i128);
        }
    }
    (t % par.mod_ as i128).rem_euclid(par.mod_ as i128) as u64
}

fn mid_out(par: &Par, g: &mut Gad, Y: &BTreeMap<String, Vec<u64>>, k1: u64) -> Vec<u64> {
    gadget_prep(g, par);
    // Xh[v][k2] = sum_r om(r*(k1+A2*k2)) * Y[v][r] mod M
    let mut Xh: BTreeMap<String, Vec<u64>> = BTreeMap::new();
    for (v, yv) in Y {
        let mut xh = Vec::with_capacity(par.A1 as usize);
        for k2 in 0..par.A1 {
            let mut t: i128 = 0;
            for r in 0..par.A1 {
                t += (par.om_e((r as i64) * ((k1 + par.A2 * k2) as i64)) as i128) * (yv[r as usize] as i128);
            }
            xh.push((t % par.mod_ as i128).rem_euclid(par.mod_ as i128) as u64);
        }
        Xh.insert(v.clone(), xh);
    }
    // C[k2] = kh[k1+A2*k2] + sum sg*Xh[u][k2]*Xh[v][k2] + sum sg*Xh[v][k2]*cl[v][k1+A2*k2]
    let mut C = Vec::with_capacity(par.A1 as usize);
    for k2 in 0..par.A1 {
        let k = k1 + par.A2 * k2;
        let mut t: i128 = g.kh[k as usize] as i128;
        for &(sg, ref u, ref v) in &g.bil {
            t += sg as i128 * (Xh[u][k2 as usize] as i128) * (Xh[v][k2 as usize] as i128);
        }
        for (idx, &(sg, ref v, ref ch)) in g.cl.iter().enumerate() {
            let _ = idx;
            t += sg as i128 * (Xh[v][k2 as usize] as i128) * (ch[k as usize] as i128);
        }
        C.push((t % par.mod_ as i128).rem_euclid(par.mod_ as i128) as u64);
    }
    // Zp[k1][j0] = sum_{k2} C[k2] * om(-j0*A2*k2) mod M
    (0..par.A1).map(|j0| {
        let mut t: i128 = 0;
        for k2 in 0..par.A1 {
            t += (C[k2 as usize] as i128) * (par.om_e(-(j0 as i64) * (par.A2 as i64) * (k2 as i64)) as i128);
        }
        (t % par.mod_ as i128).rem_euclid(par.mod_ as i128) as u64
    }).collect()
}

fn ib_out(par: &Par, Zp: &[u64], j: u64) -> u64 {
    let mut t: i128 = 0;
    for k1 in 0..par.A2 {
        t += (par.om_e(-(j as i64) * (k1 as i64)) as i128) * (Zp[k1 as usize] as i128);
    }
    ((par.Tinv as i128 * t) % par.mod_ as i128).rem_euclid(par.mod_ as i128) as u64
}

fn carry_ok(par: &Par, cs: &[u64]) -> bool {
    let mut u: i64 = 0;
    let md = 1i64 << par.d;
    for &c in cs {
        let t = par.signed(c) + u;
        if t % md != 0 { return false; }
        u = t >> par.d; // arithmetic shift (floor for negatives, matches Python >>)
    }
    u == 0
}

/// gadget_accept: the full gate-level run. Returns (accept, fa_ops, mid_ops, ib_ops, car_ops).
fn gadget_accept(par: &Par, g: &mut Gad, vals: &BTreeMap<String, u64>,
                 nd_map: &BTreeMap<String, u64>) -> (bool, u64, u64, u64, u64) {
    // dg per variable
    let mut dg: BTreeMap<String, Vec<u64>> = BTreeMap::new();
    for v in &g.vars_list() {
        let nd = *nd_map.get(v).unwrap_or(&1);
        dg.insert(v.clone(), digits(*vals.get(v).unwrap_or(&0), par.d, nd));
    }
    let mut fa_ops = 0u64;
    let mut mid_ops = 0u64;
    gadget_prep(g, par); // prep once so the op accounting below sees |cl| = |lin|
    // Zp[k1] = mid_out(g, Y, k1)
    let mut Zp: Vec<Vec<u64>> = Vec::with_capacity(par.A2 as usize);
    for k1 in 0..par.A2 {
        let mut Y: BTreeMap<String, Vec<u64>> = BTreeMap::new();
        for v in &g.vars_list() {
            let yv: Vec<u64> = (0..par.A1).map(|r| { fa_ops += 1; fa_msg(par, &dg[v], r, k1) }).collect();
            Y.insert(v.clone(), yv);
        }
        mid_ops += par.A1 * (g.bil.len() as u64 + g.cl.len() as u64) + par.A1 * g.vars_list().len() as u64;
        Zp.push(mid_out(par, g, &Y, k1));
    }
    // cs[j] = ib_out([Zp[k1][j%A1]], j)
    let mut cs = Vec::with_capacity(par.T as usize);
    let mut ib_ops = 0u64;
    for j in 0..par.T {
        let zp: Vec<u64> = (0..par.A2).map(|k1| Zp[k1 as usize][ (j % par.A1) as usize]).collect();
        cs.push(ib_out(par, &zp, j));
        ib_ops += par.A2;
    }
    let car_ops = par.T;
    (carry_ok(par, &cs), fa_ops, mid_ops, ib_ops, car_ops)
}

impl Gad {
    fn vars_list(&self) -> Vec<String> {
        let mut vs: Vec<String> = Vec::new();
        for (_, u, v) in &self.bil {
            for z in [u, v] {
                if !vs.contains(z) { vs.push(z.clone()); }
            }
        }
        for (_, v, _) in &self.lin {
            if !vs.contains(v) { vs.push(v.clone()); }
        }
        vs
    }
}

// ---- witness computation (iteration 35 logic, duplicated for self-containment) ----

fn fdiv(a: i128, b: i128) -> i128 {
    let q = a / b;
    if (a % b != 0) && ((a < 0) != (b < 0)) { q - 1 } else { q }
}

fn modinv(a: i128, m: i128) -> Option<i128> {
    if a % m == 0 { return None; }
    let mut old_r = a.rem_euclid(m);
    let mut r = m;
    let mut old_s = 1i128;
    let mut s = 0i128;
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r; old_r = r; r = t;
        let t = old_s - q * s; old_s = s; s = t;
    }
    if old_r != 1 { return None; }
    Some(old_s.rem_euclid(m))
}

fn bit_length_i(p: i128) -> u32 { (128 - p.leading_zeros()) as u32 }

/// Spec.witness: returns (vals as u64, nd_bits) or None.
fn witness_u64(p: i128, a: i128, b: i128, m: u64, R: (i128, i128),
               d: u64, nd_bits: &BTreeMap<String, u64>,
               tup: &[(i128, i128)]) -> Option<BTreeMap<String, u64>> {
    let O = 1i128 << (bit_length_i(p) + 1);
    let mut vals: BTreeMap<String, i128> = BTreeMap::new();
    for i in 0..m as usize {
        let (x, y) = tup[i];
        vals.insert(format!("x{}", i), x);
        vals.insert(format!("y{}", i), y);
        let u = x * x;
        vals.insert(format!("u{}", i), u);
        let qc = fdiv(y * y - u * x - a * x - b, p) + O;
        vals.insert(format!("qc{}", i), qc);
    }
    let mut ax = tup[0].0;
    let mut ay = tup[0].1;
    for k in 1..m as usize {
        let (bx, by) = tup[k];
        let last = (k as u64) == m - 1;
        let dx = (bx - ax).rem_euclid(p);
        if dx == 0 { return None; }
        let w = modinv(dx, p)?;
        let lam = (by - ay).rem_euclid(p) * w % p;
        vals.insert(format!("w{}", k), w);
        vals.insert(format!("lam{}", k), lam);
        vals.insert(format!("q0_{}", k), fdiv((bx - ax) * w - 1, p) + O);
        vals.insert(format!("q1_{}", k), fdiv(bx * lam - ax * lam - by + ay, p) + O);
        let sx = if last { R.0 } else { (lam * lam - ax - bx).rem_euclid(p) };
        vals.insert(format!("q2_{}", k), fdiv(lam * lam - ax - bx - sx, p) + O);
        let sy = if last { R.1 } else { (lam * (ax - sx) - ay).rem_euclid(p) };
        vals.insert(format!("q3_{}", k), fdiv(lam * ax - lam * sx - sy - ay, p) + O);
        if !last {
            vals.insert(format!("sx{}", k), sx);
            vals.insert(format!("sy{}", k), sy);
        }
        ax = sx; ay = sy;
    }
    // range check + convert to u64
    let mut out: BTreeMap<String, u64> = BTreeMap::new();
    for (name, v) in &vals {
        let bits = *nd_bits.get(name)?;
        let nd = (bits + d - 1) / d;
        let hi = 1i128 << (d * nd);
        if *v < 0 || *v >= hi { return None; }
        out.insert(name.clone(), *v as u64);
    }
    Some(out)
}

fn var_bits_i(p: i128, m: u64) -> (u64, BTreeMap<String, u64>) {
    let L = bit_length_i(p) as u64;
    let ell = (L + m - 1) / m;
    let mut nd_bits: BTreeMap<String, u64> = BTreeMap::new();
    for i in 0..m {
        nd_bits.insert(format!("x{}", i), ell);
        nd_bits.insert(format!("y{}", i), L);
        nd_bits.insert(format!("u{}", i), 2 * ell);
        nd_bits.insert(format!("qc{}", i), L + 2);
    }
    for k in 1..m {
        nd_bits.insert(format!("w{}", k), L);
        nd_bits.insert(format!("lam{}", k), L);
        for tt in 0..4 { nd_bits.insert(format!("q{}_{}", tt, k), L + 2); }
        if k < m - 1 {
            nd_bits.insert(format!("sx{}", k), L);
            nd_bits.insert(format!("sy{}", k), L);
        }
    }
    (L, nd_bits)
}

/// Build the gadget list with signed constants (for dft_const), mirroring
/// netlib.py Spec.__init__.
fn build_gadgets_signed(p: i128, a: i128, b: i128, m: u64, R: (i128, i128)) -> Vec<Gad> {
    let O = 1i128 << (bit_length_i(p) + 1);
    let p64 = p as i64; let a64 = a as i64; let b64 = b as i64;
    let Op = (O * p) as i64;
    let mut G = Vec::new();
    for i in 0..m {
        G.push(Gad { name: format!("sq{}", i),
            bil: vec![(-1, format!("x{}", i), format!("x{}", i))],
            lin: vec![(1, format!("u{}", i), 1)], konst: 0,
            cl: Vec::new(), kh: Vec::new() });
        G.push(Gad { name: format!("curve{}", i),
            bil: vec![(1, format!("y{}", i), format!("y{}", i)),
                      (-1, format!("u{}", i), format!("x{}", i))],
            lin: vec![(-1, format!("x{}", i), a64), (-1, format!("qc{}", i), p64)],
            konst: (-b + O * p) as i64,
            cl: Vec::new(), kh: Vec::new() });
    }
    let mut ax = "x0".to_string();
    let mut ay = "y0".to_string();
    for k in 1..m {
        let bx = format!("x{}", k);
        let by = format!("y{}", k);
        let w = format!("w{}", k);
        let lam = format!("lam{}", k);
        let last = k == m - 1;
        let sx = if last { None } else { Some(format!("sx{}", k)) };
        let sy = if last { None } else { Some(format!("sy{}", k)) };
        let (q0, q1, q2, q3) = (format!("q0_{}", k), format!("q1_{}", k),
                                format!("q2_{}", k), format!("q3_{}", k));
        G.push(Gad { name: format!("inv{}", k),
            bil: vec![(1, bx.clone(), w.clone()), (-1, ax.clone(), w.clone())],
            lin: vec![(-1, q0.clone(), p64)], konst: -1 + Op,
            cl: Vec::new(), kh: Vec::new() });
        G.push(Gad { name: format!("slope{}", k),
            bil: vec![(1, bx.clone(), lam.clone()), (-1, ax.clone(), lam.clone())],
            lin: vec![(-1, by.clone(), 1), (1, ay.clone(), 1), (-1, q1.clone(), p64)],
            konst: Op, cl: Vec::new(), kh: Vec::new() });
        let mut lin2 = vec![(-1i64, ax.clone(), 1i64), (-1, bx.clone(), 1), (-1, q2.clone(), p64)];
        let mut c2 = Op;
        match &sx {
            Some(s) => lin2.push((-1, s.clone(), 1)),
            None => c2 -= R.0 as i64,
        }
        G.push(Gad { name: format!("xsum{}", k),
            bil: vec![(1, lam.clone(), lam.clone())], lin: lin2, konst: c2,
            cl: Vec::new(), kh: Vec::new() });
        let mut bil3 = vec![(1i64, lam.clone(), ax.clone())];
        let mut lin3 = vec![(-1i64, ay.clone(), 1i64), (-1, q3.clone(), p64)];
        let mut c3 = Op;
        if last {
            c3 -= R.1 as i64;
            lin3.push((-1, lam.clone(), R.0 as i64));
        } else {
            bil3.push((-1, lam.clone(), sx.clone().unwrap()));
            lin3.push((-1, sy.clone().unwrap(), 1));
        }
        G.push(Gad { name: format!("ysum{}", k),
            bil: bil3, lin: lin3, konst: c3,
            cl: Vec::new(), kh: Vec::new() });
        ax = sx.clone().unwrap_or_else(|| "x0".to_string());
        ay = sy.clone().unwrap_or_else(|| "y0".to_string());
    }
    G
}

fn tuples_i(list: &[(i128, i128)], n: usize) -> Vec<Vec<(i128, i128)>> {
    if n == 0 { return vec![vec![]]; }
    let mut out = Vec::new();
    for item in list {
        for mut rest in tuples_i(list, n - 1) {
            let mut v = vec![*item];
            v.append(&mut rest);
            out.push(v);
        }
    }
    out
}

/// chain_accept (netlib.py Sim.chain_accept): val < bound via digit
/// arithmetic. bound is the variable's range bound (p-1 or B-1).
fn chain_accept(par: &Par, nd: u64, bound: u64, val: u64) -> bool {
    if bound >= (1u64 << (par.d * nd)) { return true; }
    if bound < val { return false; }
    let sl = bound - val;
    let dv = digits(val, par.d, nd);
    let ds = digits(sl, par.d, nd);
    let bd = digits(bound, par.d, nd);
    let mask = (1u64 << par.d) - 1;
    let mut u = 0u64;
    for j in 0..nd {
        let tt = dv[j as usize] + ds[j as usize] + u;
        if (tt & mask) != bd[j as usize] { return false; }
        u = tt >> par.d;
    }
    u == 0
}

/// The chains of a Spec: (var, bound) for every chained variable.
/// x_i: ('B', B-1); y_i, w_k, lam_k, sx_k, sy_k: ('p', p-1).
fn chains_of(p: i128, m: u64, B: i128) -> Vec<(String, u64)> {
    let mut out = Vec::new();
    for i in 0..m {
        out.push((format!("x{}", i), (B - 1) as u64));
        out.push((format!("y{}", i), (p - 1) as u64));
    }
    for k in 1..m {
        out.push((format!("w{}", k), (p - 1) as u64));
        out.push((format!("lam{}", k), (p - 1) as u64));
        if k < m - 1 {
            out.push((format!("sx{}", k), (p - 1) as u64));
            out.push((format!("sy{}", k), (p - 1) as u64));
        }
    }
    out
}

/// accept_full (netlib.py Sim.accept): prefix_ok (empty prefix -> true) +
/// chains + all gadget_accepts. Returns (accept, total ops).
fn accept_full(par: &Par, gadgets: &mut [Gad], vals: &BTreeMap<String, u64>,
               nd_bits: &BTreeMap<String, u64>,
               chains: &[(String, u64)]) -> (bool, u64) {
    let mut total = 0u64;
    for (name, bound) in chains {
        let nd = *nd_bits.get(name).unwrap_or(&1);
        let val = *vals.get(name).unwrap_or(&0);
        if !chain_accept(par, nd, *bound, val) { return (false, total); }
    }
    for g in gadgets.iter_mut() {
        let (acc, fa, mid, ib, car) = gadget_accept(par, g, vals, nd_bits);
        total += fa + mid + ib + car;
        if !acc { return (false, total); }
    }
    (true, total)
}

/// Group-law point addition on y^2 = x^3 + a x + b over F_p; None for the
/// point at infinity (P == -Q).
fn point_add(p: i128, a: i128, P: (i128, i128), Q: (i128, i128)) -> Option<(i128, i128)> {
    let (x1, y1) = P; let (x2, y2) = Q;
    let lam = if x1 == x2 {
        if (y1 + y2).rem_euclid(p) == 0 { return None; }
        (3 * x1 * x1 + a).rem_euclid(p) * modinv((2 * y1).rem_euclid(p), p)? % p
    } else {
        (y2 - y1).rem_euclid(p) * modinv((x2 - x1).rem_euclid(p), p)? % p
    };
    let x3 = (lam * lam - x1 - x2).rem_euclid(p);
    let y3 = (lam * (x1 - x3) - y1).rem_euclid(p);
    Some((x3, y3))
}

fn tuple_sum(p: i128, a: i128, tup: &[(i128, i128)]) -> Option<(i128, i128)> {
    let mut s = tup[0];
    for &q in &tup[1..] {
        s = point_add(p, a, s, q)?;
    }
    Some(s)
}

fn main() {
    // Cross-check configs (iteration 35's): p=7 m=2 (no x<B points),
    // p=13 m=2,3. For each config and tuple: native witness -> native
    // gadget_accept per gadget -> print (config, tuple, gadget, accept, ops).
    // crosscheck_sim.py computes the reference gadget_accept on the same
    // witnesses and diffs.
    let configs: &[(i128, i128, i128, u64, i128, i128)] = &[
        (7, 1, 3, 2, 3, 2),
        (13, 2, 3, 2, 4, 1),
        (13, 2, 3, 3, 4, 1),
    ];
    let mut tot_fa = 0u64; let mut tot_mid = 0u64; let mut tot_ib = 0u64; let mut tot_car = 0u64;
    let mut n_accept = 0u64; let mut n_gad = 0u64;
    for &(p, a, b, m, rx, ry) in configs {
        let R = (rx, ry);
        let (L, nd_bits) = var_bits_i(p, m);
        let d = (L + 2 + 1) / 2; // D=2
        let par = choose_par_small(L);
        assert_eq!(par.d, d, "Par.d mismatch");
        let mut B = 1i128;
        while B.pow(m as u32) < p { B += 1; }
        let points: Vec<(i128, i128)> = (0..B).flat_map(|x| {
            let rhs = (x * x * x + a * x + b).rem_euclid(p);
            (0..p).filter(move |&y| y * y % p == rhs).map(move |y| (x, y))
        }).collect();
        let gadgets = build_gadgets_signed(p, a, b, m, R);
        for tup in tuples_i(&points, m as usize) {
            let vals = match witness_u64(p, a, b, m, R, d, &nd_bits, &tup) {
                Some(v) => v,
                None => continue, // witness rejected (dx=0 or range) — reference too
            };
            let chains = chains_of(p, m, B);
            let mut gadgets_mut: Vec<Gad> = gadgets.iter().cloned().collect();
            let (full_acc, full_ops) = accept_full(&par, &mut gadgets_mut, &vals, &nd_bits, &chains);
            for g0 in &gadgets {
                let mut g = g0.clone();
                let (acc, fa, mid, ib, car) = gadget_accept(&par, &mut g, &vals, &nd_bits);
                tot_fa += fa; tot_mid += mid; tot_ib += ib; tot_car += car;
                n_gad += 1;
                if acc { n_accept += 1; }
                println!("{},{},{},{},{},{},{:?},{},{},{},{},{},{}",
                         p, a, b, m, rx, ry, tup, g.name, acc, fa, mid, ib, car);
            }
            println!("ACCEPT,{},{},{},{},{},{},{:?},{},{}", p, a, b, m, rx, ry, tup, full_acc, full_ops);
        }
    }
    // VALIDACCEPT pass: R := the group-law sum of a valid generic
    // decomposition, so the accept=true path is exercised (the planted R
    // above is off-curve).
    for &(p, a, b, m, _rx, _ry) in configs {
        let (L, nd_bits) = var_bits_i(p, m);
        let d = (L + 2 + 1) / 2;
        let par = choose_par_small(L);
        let mut B = 1i128;
        while B.pow(m as u32) < p { B += 1; }
        let points: Vec<(i128, i128)> = (0..B).flat_map(|x| {
            let rhs = (x * x * x + a * x + b).rem_euclid(p);
            (0..p).filter(move |&y| y * y % p == rhs).map(move |y| (x, y))
        }).collect();
        for cand in tuples_i(&points, m as usize) {
            let cand_ref: &[(i128, i128)] = &cand;
            let S = match tuple_sum(p, a, cand_ref) { Some(s) => s, None => continue };
            let vals = match witness_u64(p, a, b, m, S, d, &nd_bits, cand_ref) {
                Some(v) => v, None => continue,
            };
            let chains = chains_of(p, m, B);
            let mut gadgets = build_gadgets_signed(p, a, b, m, S);
            let (full_acc, _ops) = accept_full(&par, &mut gadgets, &vals, &nd_bits, &chains);
            println!("VALIDACCEPT,{},{},{},{},{},{},{:?},{}", p, a, b, m, S.0, S.1, cand, full_acc);
            break;
        }
    }
    eprintln!("# engine_sim measurement (kappa anchor, gate-level path):");
    eprintln!("#   gadget evaluations: {} (accepts: {})", n_gad, n_accept);
    eprintln!("#   total FA={} MID={} IB={} CAR={}", tot_fa, tot_mid, tot_ib, tot_car);
    if n_gad > 0 {
        eprintln!("#   per gadget_accept: FA={:.1} MID={:.1} IB={:.1} CAR={:.1} (total {:.1})",
                   tot_fa as f64 / n_gad as f64, tot_mid as f64 / n_gad as f64,
                   tot_ib as f64 / n_gad as f64, tot_car as f64 / n_gad as f64,
                   (tot_fa + tot_mid + tot_ib + tot_car) as f64 / n_gad as f64);
    }
}
