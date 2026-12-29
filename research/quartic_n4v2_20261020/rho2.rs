// Matched rho on E0(K): N4's plain walk (overflow-safe mod-ell adds) and a negation-map walk on
// classes {P, -P} with look-ahead, snapshot cycle checks and deterministic doubling escape.
#![allow(dead_code)]
use crate::common::*;
use crate::ghs::*;
use crate::ic2::{la2, lm2, ls2};
use std::collections::HashMap;

pub struct RhoOut {
    pub ok: bool,
    pub steps: u64,
    pub adds: u64,
    pub dps: u64,
    pub restarts: u64,
    pub lookahead: u64,
    pub cycles: u64,
    pub cycle_adds: u64,
    pub cnt: Cnt,
    pub wall: f64,
}

#[inline(always)]
fn hx(x: &K) -> u64 {
    x[0].wrapping_mul(0x9E3779B97F4A7C15) ^ x[1].wrapping_mul(0xC2B2AE3D27D4EB4F) ^ x[2]
}

/// N4's solver::rho, with la2 (identical walk for ell < 2^62).
pub fn rho_plain(inst: &Inst, k_true: u64, seed: u64) -> RhoOut {
    let ell = inst.ell;
    let ec = &inst.ec;
    let mut rng = Rng::new(seed ^ 0xABCDEF);
    let b0 = snap();
    let t0 = std::time::Instant::now();
    let target = ec.mul(&inst.g, k_true as u128);
    const R: usize = 16;
    let mut ma = [0u64; R];
    let mut mb = [0u64; R];
    let mut mp = [EP::Inf; R];
    for j in 0..R {
        if j % 2 == 0 {
            ma[j] = 1 + rng.below(ell - 1);
            mp[j] = ec.mul(&inst.g, ma[j] as u128);
        } else {
            mb[j] = 1 + rng.below(ell - 1);
            mp[j] = ec.mul(&target, mb[j] as u128);
        }
    }
    let dbits = {
        let s = (ell as f64).sqrt() / 64.0;
        (s.max(4.0).log2().floor() as u32).max(1)
    };
    let mask = (1u64 << dbits) - 1;
    let mut table: HashMap<[u64; 6], (u64, u64)> = HashMap::new();
    let (mut steps, mut dps, mut restarts) = (0u64, 0u64, 0u64);
    let maxlen = 20u64 << dbits;
    let mk = |ok: bool, steps: u64, dps: u64, restarts: u64| RhoOut { ok, steps, adds: steps, dps, restarts, lookahead: 0, cycles: 0, cycle_adds: 0, cnt: snap().since(&b0), wall: t0.elapsed().as_secs_f64() };
    loop {
        let (mut a, mut b) = (rng.below(ell), rng.below(ell));
        let mut p = ec.add(&ec.mul(&inst.g, a as u128), &ec.mul(&target, b as u128));
        let mut since_dp = 0u64;
        loop {
            let (x, y) = match &p {
                EP::Inf => break,
                EP::A(x, y) => (*x, *y),
            };
            bump_cmp(1);
            let h = hx(&x);
            if (h >> 20) & mask == 0 {
                dps += 1;
                bump_hash(1);
                let key = [x[0], x[1], x[2], y[0], y[1], y[2]];
                if let Some(&(a2, b2)) = table.get(&key) {
                    if b2 != b {
                        let num = ls2(a, a2, ell);
                        let den = ls2(b2, b, ell);
                        let k = lm2(num, inv_mod_u64(den, ell), ell);
                        let ok = ec.mul(&inst.g, k as u128) == target;
                        return mk(ok, steps, dps, restarts);
                    }
                } else {
                    table.insert(key, (a, b));
                }
                since_dp = 0;
            }
            let j = (h as usize) % R;
            p = ec.add(&p, &mp[j]);
            a = la2(a, ma[j], ell);
            b = la2(b, mb[j], ell);
            steps += 1;
            since_dp += 1;
            if since_dp > maxlen {
                restarts += 1;
                break;
            }
        }
        if steps > 60 * (ell as f64).sqrt() as u64 + 200000 {
            return mk(false, steps, dps, restarts);
        }
    }
}

/// canonical representative of {P, -P}: the y whose first nonzero coordinate is < q/2.
#[inline(always)]
fn canon(kf: &Kf, p: EP) -> (EP, bool) {
    bump_cmp(1);
    match p {
        EP::Inf => (p, false),
        EP::A(x, y) => {
            let half = kf.q() / 2;
            let first = if y[0] != 0 { y[0] } else if y[1] != 0 { y[1] } else { y[2] };
            if first > half {
                (EP::A(x, kf.neg(&y)), true)
            } else {
                (p, false)
            }
        }
    }
}
fn ptkey(p: &EP) -> [u64; 6] {
    match p {
        EP::Inf => [u64::MAX; 6],
        EP::A(x, y) => [x[2], x[1], x[0], y[2], y[1], y[0]],
    }
}

pub fn rho_neg(inst: &Inst, k_true: u64, seed: u64) -> RhoOut {
    let ell = inst.ell;
    let ec = &inst.ec;
    let kf = &ec.kf;
    let mut rng = Rng::new(seed ^ 0x4E4547);
    let b0 = snap();
    let t0 = std::time::Instant::now();
    let target = ec.mul(&inst.g, k_true as u128);
    const R: usize = 32;
    const SNAP: u64 = 128;
    let mut ma = [0u64; R];
    let mut mb = [0u64; R];
    let mut mp = [EP::Inf; R];
    for j in 0..R {
        ma[j] = 1 + rng.below(ell - 1);
        mb[j] = 1 + rng.below(ell - 1);
        mp[j] = ec.add(&ec.mul(&inst.g, ma[j] as u128), &ec.mul(&target, mb[j] as u128));
    }
    let dbits = {
        let s = (ell as f64).sqrt() / 64.0;
        (s.max(4.0).log2().floor() as u32).max(1)
    };
    let mask = (1u64 << dbits) - 1;
    let mut table: HashMap<[u64; 6], (u64, u64)> = HashMap::new();
    let mut o = RhoOut { ok: false, steps: 0, adds: 0, dps: 0, restarts: 0, lookahead: 0, cycles: 0, cycle_adds: 0, cnt: Cnt::default(), wall: 0.0 };
    let maxlen = 20u64 << dbits;
    let neg = |v: u64| if v == 0 { 0 } else { ell - v };
    // one deterministic walk step from (p, a, b): returns (p', a', b', adds used)
    let step = |p: &EP, a: u64, b: u64, o_adds: &mut u64, o_la: &mut u64| -> (EP, u64, u64) {
        let x = match p {
            EP::A(x, _) => *x,
            EP::Inf => return (EP::Inf, a, b),
        };
        let mut j = (hx(&x) as usize) % R;
        let mut res = (EP::Inf, false);
        for t in 0..R {
            let s = ec.add(p, &mp[j]);
            *o_adds += 1;
            res = canon(kf, s);
            let jn = match &res.0 {
                EP::A(xn, _) => (hx(xn) as usize) % R,
                EP::Inf => usize::MAX,
            };
            if jn != j || t == R - 1 {
                break;
            }
            *o_la += 1;
            j = (j + 1) % R;
        }
        let (na, nb) = (la2(a, ma[j], ell), la2(b, mb[j], ell));
        if res.1 {
            (res.0, neg(na), neg(nb))
        } else {
            (res.0, na, nb)
        }
    };
    loop {
        let (a0, b0_) = (rng.below(ell), rng.below(ell));
        let p0 = ec.add(&ec.mul(&inst.g, a0 as u128), &ec.mul(&target, b0_ as u128));
        let (mut p, s0) = canon(kf, p0);
        let (mut a, mut b) = if s0 { (neg(a0), neg(b0_)) } else { (a0, b0_) };
        let mut since_dp = 0u64;
        let mut snapk: Option<[u64; 6]> = None;
        let mut snap_step = 0u64;
        let mut local = 0u64;
        loop {
            let (x, y) = match &p {
                EP::Inf => break,
                EP::A(x, y) => (*x, *y),
            };
            bump_cmp(1);
            let h = hx(&x);
            if (h >> 20) & mask == 0 {
                o.dps += 1;
                bump_hash(1);
                let key = [x[0], x[1], x[2], y[0], y[1], y[2]];
                if let Some(&(a2, b2)) = table.get(&key) {
                    if b2 != b {
                        let num = ls2(a, a2, ell);
                        let den = ls2(b2, b, ell);
                        let k = lm2(num, inv_mod_u64(den, ell), ell);
                        o.ok = ec.mul(&inst.g, k as u128) == target;
                        o.cnt = snap().since(&b0);
                        o.wall = t0.elapsed().as_secs_f64();
                        return o;
                    }
                } else {
                    table.insert(key, (a, b));
                }
                since_dp = 0;
            }
            let (np, na, nb) = step(&p, a, b, &mut o.adds, &mut o.lookahead);
            p = np;
            a = na;
            b = nb;
            o.steps += 1;
            local += 1;
            since_dp += 1;
            // fruitless-cycle check against the snapshot
            let k = ptkey(&p);
            bump_cmp(1);
            if snapk == Some(k) {
                o.cycles += 1;
                let len = local - snap_step;
                // walk the cycle once, keep its minimal point, escape by doubling it
                let (mut cp, mut ca, mut cb) = (p, a, b);
                let (mut mpnt, mut mina, mut minb) = (p, a, b);
                let mut cadds = 0u64;
                let mut cla = 0u64;
                for _ in 0..len {
                    let r = step(&cp, ca, cb, &mut cadds, &mut cla);
                    cp = r.0;
                    ca = r.1;
                    cb = r.2;
                    bump_cmp(1);
                    if ptkey(&cp) < ptkey(&mpnt) {
                        mpnt = cp;
                        mina = ca;
                        minb = cb;
                    }
                }
                o.cycle_adds += cadds;
                let d = ec.add(&mpnt, &mpnt);
                o.cycle_adds += 1;
                let (dp, sg) = canon(kf, d);
                let (da, db) = (la2(mina, mina, ell), la2(minb, minb, ell));
                p = dp;
                if sg {
                    a = neg(da);
                    b = neg(db);
                } else {
                    a = da;
                    b = db;
                }
                snapk = None;
                snap_step = local;
            }
            if local % SNAP == 0 {
                snapk = Some(ptkey(&p));
                snap_step = local;
            }
            if since_dp > maxlen {
                o.restarts += 1;
                break;
            }
        }
        if o.steps > 60 * (ell as f64).sqrt() as u64 + 200000 {
            o.cnt = snap().since(&b0);
            o.wall = t0.elapsed().as_secs_f64();
            return o;
        }
    }
}

// ---------------------------------------------------------------------------------------------
// rho_neg_lanes: the rho_neg walk advanced in L lockstep lanes with one simultaneous (Montgomery)
// inversion per round.  Added 2026-12-29 for research/rho_audit_rerun_C_20261229 (AUDIT.md Plan C).
//
// Every lane runs the SAME deterministic walk as `rho_neg` (R = 32 partition, look-ahead, snapshot
// cycle check, deterministic doubling escape) and shares one distinguished-point table.  The only
// change is that the K-inversion each elliptic addition needs is taken for all lanes at once.
// Two batch-inversion variants, both exact at L = 1 (identical counted cost to `Ec::add`):
//   ink = true  ("lanesK"): Montgomery product trick on the K-elements themselves,
//                           3(L-1) K-mul + 1 K-inv  (the literal Plan C arm);
//   ink = false ("lanesQ"): Montgomery product trick on the F_q norms inside K-inversion,
//                           per lane 4+11+5+3 F_q-mul, plus 3(L-1) F_q-mul + 1 F_q-inv.
// All work goes through Kf/Fp, so it is counted by the same `Cnt`.

pub struct LaneOpts {
    pub lanes: usize,
    pub ink: bool,
}

/// Montgomery simultaneous inversion of K-elements: 3(n-1) K-mul + 1 K-inv.  n = 1 -> one K-inv.
fn batch_inv_k(kf: &Kf, d: &[K]) -> Vec<K> {
    let n = d.len();
    let mut out = vec![KZERO; n];
    if n == 0 {
        return out;
    }
    let mut pref = vec![KZERO; n];
    pref[0] = d[0];
    for i in 1..n {
        pref[i] = kf.mul(&pref[i - 1], &d[i]);
    }
    let mut u = kf.inv(&pref[n - 1]);
    for i in (1..n).rev() {
        out[i] = kf.mul(&u, &pref[i - 1]);
        u = kf.mul(&u, &d[i]);
    }
    out[0] = u;
    out
}

/// Montgomery simultaneous inversion batched on the F_q norms.  Per element the Frobenius part of
/// Kf::inv is done individually (4 + 11 + 5 F_q-mul) and only the single F_q inversion is shared:
/// 3(n-1) F_q-mul + 1 F_q-inv in total.  n = 1 reproduces Kf::inv exactly.
fn batch_inv_q(kf: &Kf, d: &[K]) -> Vec<K> {
    let n = d.len();
    let mut out = vec![KZERO; n];
    if n == 0 {
        return out;
    }
    let f = &kf.fp;
    let q = f.q;
    let mut ps = Vec::with_capacity(n);
    let mut ns = Vec::with_capacity(n);
    for a in d.iter() {
        let a1 = kf.frob(a);
        let a2 = kf.frob(&a1);
        let p = kf.mul(&a1, &a2);
        let nn = {
            bump_mul(5);
            let t0 = a[0] * p[0] % q;
            let t3 = (a[1] * p[2] + a[2] * p[1]) % q;
            (t0 + kf.c * t3) % q
        };
        ps.push(p);
        ns.push(nn);
    }
    // Montgomery in F_q
    let mut pref = vec![0u64; n];
    pref[0] = ns[0];
    for i in 1..n {
        pref[i] = f.mul(pref[i - 1], ns[i]);
    }
    let mut u = f.inv(pref[n - 1]);
    let mut nis = vec![0u64; n];
    for i in (1..n).rev() {
        nis[i] = f.mul(u, pref[i - 1]);
        u = f.mul(u, ns[i]);
    }
    nis[0] = u;
    for i in 0..n {
        out[i] = kf.mul_fq(&ps[i], nis[i]);
    }
    out
}

/// One batched round of elliptic additions.  Counted cost equals that of calling `Ec::add` on each
/// pair, except that the inversions are taken together.
fn add_batch(ec: &Ec, pairs: &[(EP, EP)], ink: bool) -> Vec<EP> {
    let kf = &ec.kf;
    let mut out = vec![EP::Inf; pairs.len()];
    // idx -> (x1, x2, num, den) for the pairs that need an inversion
    let mut idx: Vec<usize> = Vec::with_capacity(pairs.len());
    let mut nums: Vec<K> = Vec::with_capacity(pairs.len());
    let mut dens: Vec<K> = Vec::with_capacity(pairs.len());
    let mut xs: Vec<(K, K, K)> = Vec::with_capacity(pairs.len()); // (x1, x2, y1)
    for (i, (p, q)) in pairs.iter().enumerate() {
        match (p, q) {
            (EP::Inf, _) => out[i] = *q,
            (_, EP::Inf) => out[i] = *p,
            (EP::A(x1, y1), EP::A(x2, y2)) => {
                if x1 == x2 {
                    if kf.add(y1, y2) == KZERO {
                        out[i] = EP::Inf;
                        continue;
                    }
                    let x12 = kf.mul(x1, x1);
                    let three = kf.add(&kf.add(&x12, &x12), &x12);
                    let num = kf.add(&kf.add(&three, &kf.mul(&kf.add(&ec.a2, &ec.a2), x1)), &ec.a4);
                    let den = kf.add(y1, y1);
                    idx.push(i);
                    nums.push(num);
                    dens.push(den);
                    xs.push((*x1, *x2, *y1));
                } else {
                    let num = kf.sub(y2, y1);
                    let den = kf.sub(x2, x1);
                    idx.push(i);
                    nums.push(num);
                    dens.push(den);
                    xs.push((*x1, *x2, *y1));
                }
            }
        }
    }
    let inv = if ink { batch_inv_k(kf, &dens) } else { batch_inv_q(kf, &dens) };
    for (t, &i) in idx.iter().enumerate() {
        let (x1, x2, y1) = xs[t];
        let lam = kf.mul(&nums[t], &inv[t]);
        let l2 = kf.mul(&lam, &lam);
        let x3 = kf.sub(&kf.sub(&kf.sub(&l2, &ec.a2), &x1), &x2);
        let y3 = kf.sub(&kf.mul(&lam, &kf.sub(&x1, &x3)), &y1);
        out[i] = EP::A(x3, y3);
    }
    out
}

#[derive(Clone)]
struct StepSt {
    p0: EP,
    a: u64,
    b: u64,
    j: usize,
    t: usize,
}

#[derive(Clone)]
enum Mode {
    Main(StepSt),
    Cyc { left: u64, st: StepSt, mpnt: EP, mina: u64, minb: u64 },
    Dbl { mpnt: EP, mina: u64, minb: u64 },
}

struct Lane {
    p: EP,
    a: u64,
    b: u64,
    since_dp: u64,
    local: u64,
    snapk: Option<[u64; 6]>,
    snap_step: u64,
    mode: Mode,
    fresh: bool,
    at_point: bool,
}

pub fn rho_neg_lanes(inst: &Inst, k_true: u64, seed: u64, opts: &LaneOpts) -> RhoOut {
    let ell = inst.ell;
    let ec = &inst.ec;
    let kf = &ec.kf;
    let lanes_n = opts.lanes.max(1);
    let mut rng = Rng::new(seed ^ 0x4E4547);
    let b0 = snap();
    let t0 = std::time::Instant::now();
    let target = ec.mul(&inst.g, k_true as u128);
    const R: usize = 32;
    const SNAP: u64 = 128;
    let mut ma = [0u64; R];
    let mut mb = [0u64; R];
    let mut mp = [EP::Inf; R];
    for j in 0..R {
        ma[j] = 1 + rng.below(ell - 1);
        mb[j] = 1 + rng.below(ell - 1);
        mp[j] = ec.add(&ec.mul(&inst.g, ma[j] as u128), &ec.mul(&target, mb[j] as u128));
    }
    let dbits = {
        let s = (ell as f64).sqrt() / 64.0;
        (s.max(4.0).log2().floor() as u32).max(1)
    };
    let mask = (1u64 << dbits) - 1;
    let mut table: HashMap<[u64; 6], (u64, u64)> = HashMap::new();
    let mut o = RhoOut { ok: false, steps: 0, adds: 0, dps: 0, restarts: 0, lookahead: 0, cycles: 0, cycle_adds: 0, cnt: Cnt::default(), wall: 0.0 };
    let maxlen = 20u64 << dbits;
    let neg = |v: u64| if v == 0 { 0 } else { ell - v };
    let fin = |o: &mut RhoOut, b0: &Cnt, t0: &std::time::Instant| {
        o.cnt = snap().since(b0);
        o.wall = t0.elapsed().as_secs_f64();
    };

    let mut ls: Vec<Lane> = Vec::with_capacity(lanes_n);
    for _ in 0..lanes_n {
        ls.push(Lane {
            p: EP::Inf,
            a: 0,
            b: 0,
            since_dp: 0,
            local: 0,
            snapk: None,
            snap_step: 0,
            mode: Mode::Main(StepSt { p0: EP::Inf, a: 0, b: 0, j: 0, t: 0 }),
            fresh: true,
            at_point: true,
        });
    }

    loop {
        // ---- (1) (re)start lanes that need a new starting point; unbatched, as in rho_neg
        for l in ls.iter_mut() {
            if !l.fresh {
                continue;
            }
            let (a0, bb0) = (rng.below(ell), rng.below(ell));
            let p0 = ec.add(&ec.mul(&inst.g, a0 as u128), &ec.mul(&target, bb0 as u128));
            let (p, s0) = canon(kf, p0);
            l.p = p;
            let (aa, bbv) = if s0 { (neg(a0), neg(bb0)) } else { (a0, bb0) };
            l.a = aa;
            l.b = bbv;
            l.since_dp = 0;
            l.local = 0;
            l.snapk = None;
            l.snap_step = 0;
            l.fresh = false;
            l.at_point = true;
        }
        // ---- (2) at the current point: DP check, then open a Main step
        for li in 0..ls.len() {
            if ls[li].fresh || !ls[li].at_point {
                continue;
            }
            let (x, y) = match &ls[li].p {
                EP::Inf => {
                    ls[li].fresh = true;
                    continue;
                }
                EP::A(x, y) => (*x, *y),
            };
            bump_cmp(1);
            let h = hx(&x);
            if (h >> 20) & mask == 0 {
                o.dps += 1;
                bump_hash(1);
                let key = [x[0], x[1], x[2], y[0], y[1], y[2]];
                let (a, b) = (ls[li].a, ls[li].b);
                if let Some(&(a2, b2)) = table.get(&key) {
                    if b2 != b {
                        let num = ls2(a, a2, ell);
                        let den = ls2(b2, b, ell);
                        let k = lm2(num, inv_mod_u64(den, ell), ell);
                        o.ok = ec.mul(&inst.g, k as u128) == target;
                        fin(&mut o, &b0, &t0);
                        return o;
                    }
                } else {
                    table.insert(key, (a, b));
                }
                ls[li].since_dp = 0;
            }
            let j = (hx(&x) as usize) % R;
            ls[li].mode = Mode::Main(StepSt { p0: ls[li].p, a: ls[li].a, b: ls[li].b, j, t: 0 });
            ls[li].at_point = false;
        }
        if ls.iter().all(|l| l.fresh) {
            if o.steps > 60 * (ell as f64).sqrt() as u64 + 200000 {
                fin(&mut o, &b0, &t0);
                return o;
            }
            continue;
        }
        // ---- (3) one add per active lane, taken with one simultaneous inversion
        let mut act: Vec<usize> = Vec::with_capacity(ls.len());
        let mut pairs: Vec<(EP, EP)> = Vec::with_capacity(ls.len());
        for li in 0..ls.len() {
            if ls[li].fresh || ls[li].at_point {
                continue;
            }
            let pr = match &ls[li].mode {
                Mode::Main(st) => (st.p0, mp[st.j]),
                Mode::Cyc { st, .. } => (st.p0, mp[st.j]),
                Mode::Dbl { mpnt, .. } => (*mpnt, *mpnt),
            };
            act.push(li);
            pairs.push(pr);
        }
        if act.is_empty() {
            continue;
        }
        let sums = add_batch(ec, &pairs, opts.ink);
        // ---- (4) consume the results
        for (t, &li) in act.iter().enumerate() {
            let s = sums[t];
            let dummy = Mode::Main(StepSt { p0: EP::Inf, a: 0, b: 0, j: 0, t: 0 });
            let mode = std::mem::replace(&mut ls[li].mode, dummy);
            match mode {
                Mode::Main(mut st) => {
                    o.adds += 1;
                    let res = canon(kf, s);
                    let jn = match &res.0 {
                        EP::A(xn, _) => (hx(xn) as usize) % R,
                        EP::Inf => usize::MAX,
                    };
                    if jn == st.j && st.t < R - 1 {
                        o.lookahead += 1;
                        st.t += 1;
                        st.j = (st.j + 1) % R;
                        ls[li].mode = Mode::Main(st);
                        continue;
                    }
                    let (na, nb) = (la2(st.a, ma[st.j], ell), la2(st.b, mb[st.j], ell));
                    let (np, na, nb) = if res.1 { (res.0, neg(na), neg(nb)) } else { (res.0, na, nb) };
                    ls[li].p = np;
                    ls[li].a = na;
                    ls[li].b = nb;
                    o.steps += 1;
                    ls[li].local += 1;
                    ls[li].since_dp += 1;
                    let kk = ptkey(&ls[li].p);
                    bump_cmp(1);
                    if ls[li].snapk == Some(kk) {
                        o.cycles += 1;
                        let len = ls[li].local - ls[li].snap_step;
                        let (p, a, b) = (ls[li].p, ls[li].a, ls[li].b);
                        let j0 = match &p {
                            EP::A(xn, _) => (hx(xn) as usize) % R,
                            EP::Inf => 0,
                        };
                        ls[li].mode = Mode::Cyc { left: len, st: StepSt { p0: p, a, b, j: j0, t: 0 }, mpnt: p, mina: a, minb: b };
                        continue;
                    }
                    if ls[li].local % SNAP == 0 {
                        ls[li].snapk = Some(ptkey(&ls[li].p));
                        ls[li].snap_step = ls[li].local;
                    }
                    if ls[li].since_dp > maxlen {
                        o.restarts += 1;
                        ls[li].fresh = true;
                    }
                    ls[li].at_point = true;
                }
                Mode::Cyc { left, mut st, mpnt, mina, minb } => {
                    o.cycle_adds += 1;
                    let res = canon(kf, s);
                    let jn = match &res.0 {
                        EP::A(xn, _) => (hx(xn) as usize) % R,
                        EP::Inf => usize::MAX,
                    };
                    if jn == st.j && st.t < R - 1 {
                        st.t += 1;
                        st.j = (st.j + 1) % R;
                        ls[li].mode = Mode::Cyc { left, st, mpnt, mina, minb };
                        continue;
                    }
                    let (na, nb) = (la2(st.a, ma[st.j], ell), la2(st.b, mb[st.j], ell));
                    let (np, na, nb) = if res.1 { (res.0, neg(na), neg(nb)) } else { (res.0, na, nb) };
                    bump_cmp(1);
                    let (mpnt, mina, minb) = if ptkey(&np) < ptkey(&mpnt) { (np, na, nb) } else { (mpnt, mina, minb) };
                    if left > 1 {
                        let j0 = match &np {
                            EP::A(xn, _) => (hx(xn) as usize) % R,
                            EP::Inf => 0,
                        };
                        ls[li].mode = Mode::Cyc { left: left - 1, st: StepSt { p0: np, a: na, b: nb, j: j0, t: 0 }, mpnt, mina, minb };
                    } else {
                        ls[li].mode = Mode::Dbl { mpnt, mina, minb };
                    }
                }
                Mode::Dbl { mpnt: _, mina, minb } => {
                    o.cycle_adds += 1;
                    let (dp, sg) = canon(kf, s);
                    let (da, db) = (la2(mina, mina, ell), la2(minb, minb, ell));
                    ls[li].p = dp;
                    if sg {
                        ls[li].a = neg(da);
                        ls[li].b = neg(db);
                    } else {
                        ls[li].a = da;
                        ls[li].b = db;
                    }
                    ls[li].snapk = None;
                    ls[li].snap_step = ls[li].local;
                    if ls[li].local % SNAP == 0 {
                        ls[li].snapk = Some(ptkey(&ls[li].p));
                        ls[li].snap_step = ls[li].local;
                    }
                    if ls[li].since_dp > maxlen {
                        o.restarts += 1;
                        ls[li].fresh = true;
                    }
                    ls[li].at_point = true;
                }
            }
        }
        if o.steps > 60 * (ell as f64).sqrt() as u64 + 200000 {
            fin(&mut o, &b0, &t0);
            return o;
        }
    }
}
