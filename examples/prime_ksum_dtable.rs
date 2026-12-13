//! k-SUM oracle round: the witness-carrying D-table route at its own
//! optimal base size, against the m=4 full-probe baseline (the lab
//! incumbent decomposition), counted adds as the metric.
//!
//! Protocol (frozen before any run):
//! `research/ksum_oracle_round_20261209/PROTOCOL.md`
//! (study `crypto-ksum-dtable-20261209`, PR #7579).
//!
//! ```bash
//! # frozen seed manifest — run first, commit before any solve run
//! cargo run --release --example prime_ksum_dtable -- --manifest-only
//!
//! # in-batch matrix: dtable at its own optimum; fullprobe at beta=1/3
//! # (headline baseline) and beta=1/5 (accounting control vs the L1 grid);
//! # k=40 runs the dtable arm only (baseline cited cross-study, PROTOCOL §3)
//! cargo run --release --example prime_ksum_dtable -- \
//!     --out research/ksum_oracle_round_20261209/artifacts
//! ```
//!
//! Public synthetic known-answer only.  The scalar `d` is a validation-only
//! sidecar; both arms see only `(curve, G, Q)`.  Development evidence on a
//! shared, non-isolated host: no vs_rho claim.

use crypto_lib::cryptanalysis::ec_ic_graph::{
    curve_order_bsgs, is_prime_u64, Affine, Curve64, Echelon, Fp, FxHasher, Jac,
};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::hash::BuildHasherDefault;
use std::time::Instant;

const STUDY: &str = "crypto-ksum-dtable-20261209";
const PROTOCOL_VERSION: &str = "v1";
/// L1's frozen curve family: y^2 = x^3 - 3x + 40; first prime p > 2^k with
/// p = 3 (mod 4) and prime group order (NOTES.md §3 records these exact
/// primes and orders; verified at runtime here).
const L1_CURVES: &[(u32, u64, u64, u64)] = &[
    (24, 16777291, 40, 16773299),
    (28, 268436759, 40, 268440979),
    (32, 4294967687, 40, 4294939709),
    (36, 68719484831, 40, 68719634611),
    (40, 1099511628359, 40, 1099510541267),
    // Amendment v2 (PROTOCOL.md §8): the ledger's 44-bit frontier anchor.
    // p = 2^44 - 17 (largest prime < 2^44 with p = 3 mod 4); the L1 family
    // b=40 has composite order here (17592187030726), so the deterministic
    // ladder fallback (find_prime_order_curve(p, p-3, 1, 4096)) gives b=95
    // with prime order n = 17592192476281 — the ledger anchor's order, so
    // the cross-study baseline comparison holds.
    (44, 17592186044399, 95, 17592192476281),
];
const REPS: &[u8] = &[1, 2, 3];
/// Frozen walk constants (ec_ic_graph sampler pattern).
const WALKS: usize = 2;
const BLOCK: usize = 1024;
const RESTART_EVERY: u64 = 1 << 14;
const MAX_ATTEMPTS: u64 = 50_000_000;
/// Arm-separated residual-stream constants (PROTOCOL.md §4; frozen here,
/// emitted by the manifest).
const DTABLE_STREAM: u64 = 0x0d7ab1e2_a1b2c301;
const FPROBE_STREAM: u64 = 0x0d7ab1e2_a1b2c302;

// ── Beacon mode (T2 held-out check; frozen in
// research/ksum_dtable_t2_beacon_20261210/PROTOCOL.md before any run) ──
// The beacon master seed is derived from the hash of the commit that
// froze the six-size fit (amendment v2 results), so the held-out
// instances postdate and depend on the frozen fit, per the T2
// held-out-size rule (docs/ic/SUCCESS_CRITERIA.md item 6).
const BEACON_STUDY: &str = "crypto-ksum-dtable-beacon-20261210";
const BEACON_FIT_COMMIT: &str = "e147c81d7688589e5f5e2cf2636b88fe1b254151";
const BEACON_DOMAIN: &[u8] = b"ksum-dtable/beacon/v1";

/// Beacon curves. k=36 and k=44 carry the v1/v2 curves with fresh
/// held-out seeds (seed generalization). k=42 is a held-out size not in
/// the fit: the frozen v1 curve rule (first prime p > 2^42 with
/// p = 3 (mod 4) and prime L1-family b=40 order; the rule reproduces
/// the recorded 24-bit curve exactly, checked by probe before freezing).
const BEACON_CURVES: &[(u32, u64, u64, u64)] = &[
    (36, 68719484831, 40, 68719634611),
    (42, 4398046515427, 40, 4398049623391),
    (44, 17592186044399, 95, 17592192476281),
];

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn master_seed() -> [u8; 32] {
    use sha2::{Digest, Sha256};
    let d = Sha256::digest(b"isogeny-labs/crypto/ksum-dtable/2026-12-09/v1");
    let mut m = [0u8; 32];
    m.copy_from_slice(&d);
    m
}

fn master_seed_beacon() -> [u8; 32] {
    use sha2::{Digest, Sha256};
    let d = Sha256::digest(
        format!("isogeny-labs/crypto/ksum-dtable/beacon/v1/{BEACON_FIT_COMMIT}").as_bytes(),
    );
    let mut m = [0u8; 32];
    m.copy_from_slice(&d);
    m
}

fn fixture_seed(master: &[u8; 32], domain: &[u8], p: u64, k: u8, rep: u8) -> u64 {
    use sha2::{Digest, Sha256};
    let mut h = Sha256::new();
    h.update(domain);
    h.update([0u8]);
    h.update(master);
    h.update(p.to_be_bytes());
    h.update([k]);
    h.update([rep]);
    let d = h.finalize();
    let mut out = [0u8; 8];
    out.copy_from_slice(&d[..8]);
    u64::from_be_bytes(out)
}

/// Factor base: points with the smallest x >= 2 (L1 convention — logs
/// unknown).
fn build_base_x2(curve: &Curve64, size: usize) -> Vec<Affine> {
    let mut pts = Vec::with_capacity(size);
    let mut x = 2u64;
    while pts.len() < size && x < curve.fp.p {
        if let Some(pt) = curve.lift_x(x) {
            pts.push(pt);
        }
        x += 1;
    }
    pts
}

/// One signed pair-spectrum entry: the point s*(P_i + P_j), with witness
/// (i, j, sign).
#[derive(Clone, Copy, Debug)]
struct S2Entry {
    x: u64, // Montgomery
    y: u64, // Montgomery
    i: u32,
    j: u32,
    sign: i32, // +1 or -1
}

/// Build the signed S2 (both signs of every pair sum).  Counted: the
/// unsigned pair sums are B(B+1)/2 group additions.
type S2Index = HashMap<u64, u32, BuildHasherDefault<FxHasher>>;

fn build_signed_s2(curve: &Curve64, fb: &[Affine]) -> (Vec<S2Entry>, S2Index, u64) {
    let fp = &curve.fp;
    let b = fb.len();
    let mut unsigned: Vec<Affine> = Vec::with_capacity(b * (b + 1) / 2);
    let per_chunk = 1usize << 16;
    let mut num: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut den: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut owners: Vec<(usize, usize, bool)> = Vec::with_capacity(per_chunk);

    let flush = |num: &mut Vec<u64>,
                 den: &mut Vec<u64>,
                 owners: &mut Vec<(usize, usize, bool)>,
                 unsigned: &mut Vec<Affine>| {
        fp.batch_inv(den);
        for ((nn, dd), (i, j, is_double)) in num.iter().zip(den.iter()).zip(owners.iter()) {
            if *dd == 0 {
                continue; // 2-torsion doubling: undefined, skipped
            }
            let lambda = fp.mul(*nn, *dd);
            let pt = if *is_double {
                let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), fb[*i].x), fb[*i].x);
                let y3 = fp.sub(fp.mul(lambda, fp.sub(fb[*i].x, x3)), fb[*i].y);
                Affine { x: x3, y: y3 }
            } else {
                let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), fb[*i].x), fb[*j].x);
                let y3 = fp.sub(fp.mul(lambda, fp.sub(fb[*i].x, x3)), fb[*i].y);
                Affine { x: x3, y: y3 }
            };
            unsigned.push(pt);
        }
        num.clear();
        den.clear();
        owners.clear();
    };

    for i in 0..b {
        let pi = fb[i];
        {
            let x2 = fp.mul(pi.x, pi.x);
            num.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
            den.push(fp.double(pi.y));
            owners.push((i, i, true));
            if num.len() == per_chunk {
                flush(&mut num, &mut den, &mut owners, &mut unsigned);
            }
        }
        for j in (i + 1)..b {
            let pj = fb[j];
            num.push(fp.sub(pj.y, pi.y));
            den.push(fp.sub(pj.x, pi.x));
            owners.push((i, j, false));
            if num.len() == per_chunk {
                flush(&mut num, &mut den, &mut owners, &mut unsigned);
            }
        }
    }
    if !num.is_empty() {
        flush(&mut num, &mut den, &mut owners, &mut unsigned);
    }
    let adds = unsigned.len() as u64;

    // Signed entries in the same enumeration order (doubling first per i).
    let mut entries: Vec<S2Entry> = Vec::with_capacity(unsigned.len() * 2);
    let mut index: S2Index = S2Index::with_capacity_and_hasher(
        unsigned.len() * 2,
        BuildHasherDefault::<FxHasher>::default(),
    );
    let mut k = 0usize;
    for i in 0..b {
        {
            let pt = unsigned[k];
            let neg = Affine {
                x: pt.x,
                y: fp.neg(pt.y),
            };
            index
                .entry(fp.from_mont(pt.x))
                .or_insert(entries.len() as u32);
            entries.push(S2Entry {
                x: pt.x,
                y: pt.y,
                i: i as u32,
                j: i as u32,
                sign: 1,
            });
            index
                .entry(fp.from_mont(neg.x))
                .or_insert(entries.len() as u32);
            entries.push(S2Entry {
                x: neg.x,
                y: neg.y,
                i: i as u32,
                j: i as u32,
                sign: -1,
            });
            k += 1;
        }
        for j in (i + 1)..b {
            let pt = unsigned[k];
            let neg = Affine {
                x: pt.x,
                y: fp.neg(pt.y),
            };
            index
                .entry(fp.from_mont(pt.x))
                .or_insert(entries.len() as u32);
            entries.push(S2Entry {
                x: pt.x,
                y: pt.y,
                i: i as u32,
                j: j as u32,
                sign: 1,
            });
            index
                .entry(fp.from_mont(neg.x))
                .or_insert(entries.len() as u32);
            entries.push(S2Entry {
                x: neg.x,
                y: neg.y,
                i: i as u32,
                j: j as u32,
                sign: -1,
            });
            k += 1;
        }
    }
    debug_assert_eq!(k, unsigned.len());
    (entries, index, adds)
}

/// D-table: materialize D = S2s + S2s with one witness pair per distinct
/// sum.  Counted: every computed pair sum is one group addition.
struct DTable {
    slots: Vec<u64>, // [x_canon, u_idx | v_idx << 32]; empty = u64::MAX
    capacity: usize,
    entries: usize,
    collapsed: usize,
    degenerate: usize,
    adds: u64,
}

const DT_EMPTY: u64 = u64::MAX;

#[inline]
fn fx(x: u64) -> usize {
    use std::hash::Hasher;
    let mut h = FxHasher::default();
    h.write_u64(x);
    h.finish() as usize
}

fn build_dtable(curve: &Curve64, s2: &[S2Entry]) -> DTable {
    let fp = &curve.fp;
    let n = s2.len();
    let pairs = (n as u128) * (n as u128 + 1) / 2;
    let mut capacity = 1usize;
    while (capacity as u128) < pairs * 2 {
        capacity <<= 1;
    }
    let mut graph = DTable {
        slots: vec![DT_EMPTY; capacity * 2],
        capacity,
        entries: 0,
        collapsed: 0,
        degenerate: 0,
        adds: 0,
    };

    let per_chunk = 1usize << 16;
    let mut num: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut den: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut owners: Vec<(u32, u32)> = Vec::with_capacity(per_chunk);

    let flush = |num: &mut Vec<u64>,
                 den: &mut Vec<u64>,
                 owners: &mut Vec<(u32, u32)>,
                 graph: &mut DTable| {
        fp.batch_inv(den);
        for ((nn, dd), (u, v)) in num.iter().zip(den.iter()).zip(owners.iter()) {
            if *dd == 0 {
                graph.degenerate += 1;
                continue;
            }
            let su = &s2[*u as usize];
            let sv = &s2[*v as usize];
            let lambda = fp.mul(*nn, *dd);
            let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), su.x), sv.x);
            let key = fp.from_mont(x3);
            let val = (*u as u64) | ((*v as u64) << 32);
            let mask = graph.capacity - 1;
            let mut idx = fx(key) & mask;
            loop {
                let x = graph.slots[2 * idx];
                if x == DT_EMPTY {
                    graph.slots[2 * idx] = key;
                    graph.slots[2 * idx + 1] = val;
                    graph.entries += 1;
                    break;
                }
                if x == key {
                    graph.slots[2 * idx + 1] = val;
                    graph.collapsed += 1;
                    break;
                }
                idx = (idx + 1) & mask;
            }
        }
        num.clear();
        den.clear();
        owners.clear();
    };

    for u in 0..n {
        let su = &s2[u];
        for v in u..n {
            let sv = &s2[v];
            let dx = fp.sub(sv.x, su.x);
            if dx == 0 {
                if su.y == sv.y {
                    // doubling 2*su
                    let x2 = fp.mul(su.x, su.x);
                    num.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
                    den.push(fp.double(su.y));
                } else {
                    graph.degenerate += 1; // su + (-su) = infinity: no affine key
                    continue;
                }
            } else {
                num.push(fp.sub(sv.y, su.y));
                den.push(dx);
            }
            owners.push((u as u32, v as u32));
            graph.adds += 1;
            if num.len() == per_chunk {
                flush(&mut num, &mut den, &mut owners, &mut graph);
            }
        }
    }
    if !num.is_empty() {
        flush(&mut num, &mut den, &mut owners, &mut graph);
    }
    graph
}

impl DTable {
    fn get(&self, x_canon: u64) -> Option<(u32, u32)> {
        let mask = self.capacity - 1;
        let mut idx = fx(x_canon) & mask;
        loop {
            let x = self.slots[2 * idx];
            if x == DT_EMPTY {
                return None;
            }
            if x == x_canon {
                let val = self.slots[2 * idx + 1];
                return Some(((val & 0xffff_ffff) as u32, (val >> 32) as u32));
            }
            idx = (idx + 1) & mask;
        }
    }
}

/// Resolve the witness signs against the residual R: the stored witness is
/// valid up to the global sign (R = s*(Pt_u + Pt_v) with s = ±1 determined
/// by y).  Returns (su, sv, consistent): the sign-corrected entries, or the
/// stored ones with consistent=false when the witnesses do not explain R.
fn resolve_signs(
    curve: &Curve64,
    fb: &[Affine],
    su: S2Entry,
    sv: S2Entry,
    r: Affine,
) -> (S2Entry, S2Entry, bool) {
    let fp = &curve.fp;
    let pu = curve.add(fb[su.i as usize], fb[su.j as usize]);
    let pv = curve.add(fb[sv.i as usize], fb[sv.j as usize]);
    let (Some(pu), Some(pv)) = (pu, pv) else {
        return (su, sv, false);
    };
    let pt_u = if su.sign > 0 {
        pu
    } else {
        Affine {
            x: pu.x,
            y: fp.neg(pu.y),
        }
    };
    let pt_v = if sv.sign > 0 {
        pv
    } else {
        Affine {
            x: pv.x,
            y: fp.neg(pv.y),
        }
    };
    let sum = match curve.add(pt_u, pt_v) {
        Some(s) => s,
        None => return (su, sv, false),
    };
    if sum.x != r.x {
        return (su, sv, false);
    }
    if sum.y == r.y {
        (su, sv, true)
    } else if sum.y == fp.neg(r.y) {
        // R = -(Pt_u + Pt_v): flip both signs (each entry's opposite is in S2s)
        (
            S2Entry {
                sign: -su.sign,
                ..su
            },
            S2Entry {
                sign: -sv.sign,
                ..sv
            },
            true,
        )
    } else {
        (su, sv, false)
    }
}

/// Collect B rows for one target with one arm; shared walk, row layout, LA
/// and verification.
#[allow(clippy::too_many_arguments)]
fn collect_and_solve(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    arm: &str,
    fb: &[Affine],
    s2: &[S2Entry],
    s2_index: &S2Index,
    dtable: Option<&DTable>,
    d_true: u64,
    walk_seed: u64,
    max_attempts: u64,
) -> Value {
    let fp = &curve.fp;
    let n = curve.n;
    let fexp = Fp::new(n);
    let need_cols = fb.len() + 1;
    let mut basis = Echelon::new(need_cols);

    let mut state = walk_seed ^ 0x9e37_79b9_7f4a_7c15;
    let mut next_u64 = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut restarts = 0u64;
    let mut restart = || -> Option<(Jac, u64, u64)> {
        for _ in 0..8 {
            let alpha = (next_u64() % (n - 1)) + 1;
            let beta = next_u64() % n;
            let ag = curve.scalar_mul(alpha, g)?;
            let bq = curve.scalar_mul(beta, q)?;
            let Some(r) = curve.add(ag, bq) else { continue };
            restarts += 1;
            return Some((curve.jac_from_affine(r), alpha, beta));
        }
        None
    };

    let mut cw: Vec<Jac> = Vec::with_capacity(WALKS);
    let mut aw: Vec<u64> = Vec::with_capacity(WALKS);
    let mut bw: Vec<u64> = Vec::with_capacity(WALKS);
    let mut since: Vec<u64> = Vec::with_capacity(WALKS);
    let mut termv: Vec<bool> = Vec::with_capacity(WALKS);
    for _ in 0..WALKS {
        let (r, a, b) = restart().expect("restart");
        cw.push(r);
        aw.push(a);
        bw.push(b);
        since.push(0);
        termv.push(false);
    }

    let mut attempts: u64 = 0;
    let mut hits: u64 = 0;
    let mut probe_checks: u64 = 0;
    let mut sign_mismatches: u64 = 0;
    let mut indep_rows: u64 = 0;
    let mut dep_rows: u64 = 0;

    let mut pts: Vec<Jac> = Vec::with_capacity(BLOCK);
    let mut alphas: Vec<u64> = Vec::with_capacity(BLOCK);
    let mut zs: Vec<u64> = Vec::with_capacity(BLOCK);
    let mut affines: Vec<Affine> = Vec::with_capacity(BLOCK);
    let mut dens: Vec<u64> = Vec::with_capacity(s2.len());

    let t_collect = Instant::now();
    while basis.rank() < need_cols && attempts < max_attempts {
        pts.clear();
        alphas.clear();
        let take = (max_attempts - attempts).min(BLOCK as u64) as usize;
        let per = take.div_ceil(WALKS).max(1);
        let mut produced = 0usize;
        'gen: for _step in 0..per {
            for w in 0..WALKS {
                if produced >= take {
                    break 'gen;
                }
                pts.push(cw[w]);
                alphas.push(aw[w]);
                produced += 1;
                match curve.jac_add_affine(cw[w], g) {
                    Some(next) => {
                        cw[w] = next;
                        aw[w] = if aw[w] + 1 == n { 0 } else { aw[w] + 1 };
                    }
                    None => termv[w] = true,
                }
            }
        }
        attempts += produced as u64;
        for w in 0..WALKS {
            since[w] += produced as u64 / WALKS as u64;
        }

        zs.clear();
        zs.extend(pts.iter().map(|p| p.z));
        fp.batch_inv(&mut zs);

        affines.clear();
        for (k, p) in pts.iter().enumerate() {
            let zi = zs[k];
            let zi2 = fp.mul(zi, zi);
            let xa = fp.mul(p.x, zi2);
            let ya = fp.mul(p.y, fp.mul(zi2, zi));
            affines.push(Affine { x: xa, y: ya });
        }

        if arm == "dtable" {
            let dt = dtable.expect("dtable arm");
            for (k, pt) in affines.iter().enumerate() {
                let x_canon = fp.from_mont(pt.x);
                let Some((u, v)) = dt.get(x_canon) else {
                    continue;
                };
                hits += 1;
                let (su, sv, consistent) =
                    resolve_signs(curve, fb, s2[u as usize], s2[v as usize], *pt);
                if !consistent {
                    sign_mismatches += 1;
                }
                let s1 = fexp.to_mont(((su.sign as i64).rem_euclid(fexp.p as i64)) as u64);
                let s2v = fexp.to_mont(((sv.sign as i64).rem_euclid(fexp.p as i64)) as u64);
                let mut coeffs = vec![0u64; need_cols + 1];
                coeffs[su.i as usize] = fexp.add(coeffs[su.i as usize], s1);
                coeffs[su.j as usize] = fexp.add(coeffs[su.j as usize], s1);
                coeffs[sv.i as usize] = fexp.add(coeffs[sv.i as usize], s2v);
                coeffs[sv.j as usize] = fexp.add(coeffs[sv.j as usize], s2v);
                coeffs[need_cols - 1] = fexp.neg(fexp.to_mont(bw[k % WALKS] % fexp.p));
                coeffs[need_cols] = fexp.to_mont(alphas[k] % fexp.p);
                if basis.push(&fexp, &coeffs) {
                    indep_rows += 1;
                } else {
                    dep_rows += 1;
                }
            }
        } else {
            // fullprobe: per residual, probe b = R - e = R + (-e) for every
            // S2 entry e (batched).  A hit gives R = e + b, so the row pairs
            // the iterated entry e (unflipped) with the resolved b witness.
            dens.clear();
            dens.resize(s2.len(), 0);
            for (k, pt) in affines.iter().enumerate() {
                for (eidx, e) in s2.iter().enumerate() {
                    // slope denominator of R + (-e): (R.x - (-e).x) = R.x - e.x
                    // (the x-coordinate of -e is e.x; only the y flips)
                    dens[eidx] = fp.sub(pt.x, e.x);
                }
                fp.batch_inv(&mut dens);
                probe_checks += s2.len() as u64;
                for (eidx, e) in s2.iter().enumerate() {
                    let dxr = dens[eidx]; // (e.x + R.x)^-1
                    let (x3, y3);
                    if dxr == 0 {
                        // R.x = e.x: R = e (generic) or R = -e.
                        if e.y == pt.y {
                            continue; // R = e: b = infinity, no affine key
                        }
                        if e.y == 0 {
                            continue; // 2-torsion: undefined
                        }
                        // R = -e: b = -2e; x(-2e) = x(2e), y(-2e) = -y(2e)
                        let ex2 = fp.mul(e.x, e.x);
                        let lam_num = fp.add(fp.add(fp.double(ex2), ex2), curve.a);
                        let lam = fp.mul(lam_num, fp.inv(fp.double(e.y)));
                        let x2e = fp.sub(fp.mul(lam, lam), fp.double(e.x));
                        let y2e = fp.sub(fp.mul(lam, fp.sub(e.x, x2e)), e.y);
                        x3 = x2e;
                        y3 = fp.neg(y2e);
                    } else {
                        // b = R + (-e), with -e = (e.x, -e.y):
                        //   lambda = (-e.y - R.y)/(e.x - R.x) = (R.y + e.y)/(R.x - e.x)
                        //   x3 = lambda^2 - R.x - e.x ;  y3 = lambda*(R.x - x3) - R.y
                        let dy = fp.add(pt.y, e.y);
                        let lambda = fp.mul(dy, dxr);
                        x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), pt.x), e.x);
                        y3 = fp.sub(fp.mul(lambda, fp.sub(pt.x, x3)), pt.y);
                    }
                    let x3_canon = fp.from_mont(x3);
                    let Some(&bidx) = s2_index.get(&x3_canon) else {
                        continue;
                    };
                    hits += 1;
                    let bv_stored = s2[bidx as usize];
                    // b = eps * (unsigned sum): eps from the y of R - e
                    let eps: i32 = if y3 == bv_stored.y {
                        1
                    } else if y3 == fp.neg(bv_stored.y) {
                        -1
                    } else {
                        sign_mismatches += 1;
                        1
                    };
                    let bv = S2Entry {
                        sign: eps,
                        ..bv_stored
                    };
                    // full group check (uncounted, independent): e + b == ±R
                    let (au2, bv2, ok) = resolve_signs(curve, fb, *e, bv, *pt);
                    if !ok {
                        sign_mismatches += 1;
                    }
                    let s1 = fexp.to_mont(((au2.sign as i64).rem_euclid(fexp.p as i64)) as u64);
                    let s2v = fexp.to_mont(((bv2.sign as i64).rem_euclid(fexp.p as i64)) as u64);
                    let mut coeffs = vec![0u64; need_cols + 1];
                    coeffs[au2.i as usize] = fexp.add(coeffs[au2.i as usize], s1);
                    coeffs[au2.j as usize] = fexp.add(coeffs[au2.j as usize], s1);
                    coeffs[bv2.i as usize] = fexp.add(coeffs[bv2.i as usize], s2v);
                    coeffs[bv2.j as usize] = fexp.add(coeffs[bv2.j as usize], s2v);
                    coeffs[need_cols - 1] = fexp.neg(fexp.to_mont(bw[k % WALKS] % fexp.p));
                    coeffs[need_cols] = fexp.to_mont(alphas[k] % fexp.p);
                    if basis.push(&fexp, &coeffs) {
                        indep_rows += 1;
                    } else {
                        dep_rows += 1;
                    }
                    if basis.rank() >= need_cols {
                        break;
                    }
                }
                if basis.rank() >= need_cols {
                    break;
                }
            }
        }

        for w in 0..WALKS {
            if termv[w] || since[w] >= RESTART_EVERY {
                match restart() {
                    Some((nr, na, nb)) => {
                        cw[w] = nr;
                        aw[w] = na;
                        bw[w] = nb;
                        since[w] = 0;
                        termv[w] = false;
                    }
                    None => termv[w] = true,
                }
            }
        }
    }
    let collect_ms = t_collect.elapsed().as_secs_f64() * 1e3;

    let t_la = Instant::now();
    let solution = basis.solve(&fexp);
    let la_ms = t_la.elapsed().as_secs_f64() * 1e3;
    let mut verified = false;
    let mut recovered = String::new();
    let mut d_agrees = false;
    if let Some(sol) = solution {
        let d = fexp.from_mont(sol[need_cols - 1]) % n;
        recovered = d.to_string();
        verified = d != 0 && d < n && curve.scalar_mul(d, g).map(|pt| pt == q).unwrap_or(false);
        d_agrees = d == d_true;
    }

    json!({
        "arm": arm,
        "attempts": attempts,
        "hits": hits,
        "rank": basis.rank(),
        "need_cols": need_cols,
        "probe_checks": probe_checks,
        "independent_rows": indep_rows,
        "dependent_rows": dep_rows,
        "sign_mismatches": sign_mismatches,
        "restarts": restarts,
        "collect_ms": collect_ms,
        "la_ms": la_ms,
        "recovered_d": recovered,
        "verified_dg_eq_q": verified,
        "d_agrees_sidecar": d_agrees,
    })
}

fn loadavg() -> String {
    std::fs::read_to_string("/proc/loadavg")
        .unwrap_or_default()
        .trim()
        .to_string()
}

fn vmhwm_kb() -> u64 {
    let s = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    for l in s.lines() {
        if let Some(v) = l.strip_prefix("VmHWM:") {
            return v.trim().trim_end_matches("kB").trim().parse().unwrap_or(0);
        }
    }
    0
}

/// Frozen base sizes (PROTOCOL.md §3): dtable at its own optimum
/// B = round((6*c_walk*r)^(1/7)) with c_walk = 3; fullprobe at beta = 1/3
/// (B = round((3r/2)^(1/3))) and beta = 1/5 (B = round(r^(1/5))).
fn b_dtable(r: u64) -> usize {
    ((18u128 * r as u128) as f64).powf(1.0 / 7.0).round() as usize
}
fn b_base3(r: u64) -> usize {
    (1.5 * r as f64).cbrt().round() as usize
}
fn b_base5(r: u64) -> usize {
    (r as f64).powf(0.2).round() as usize
}

fn write_json(path: &str, v: &Value) {
    if let Some(parent) = std::path::Path::new(path).parent() {
        let _ = std::fs::create_dir_all(parent);
    }
    std::fs::write(path, serde_json::to_string_pretty(v).unwrap()).expect("write artifact");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    // --beacon: the T2 held-out check (PROTOCOL.md of the beacon study,
    // frozen before the run): fresh held-out seeds derived from the frozen
    // fit's commit hash, dtable arm only, held-out size k=42 added.
    let beacon = args.iter().any(|a| a == "--beacon");
    let mut out = String::from(if beacon {
        "research/ksum_dtable_t2_beacon_20261210/artifacts"
    } else {
        "research/ksum_oracle_round_20261209/artifacts"
    });
    if let Some(pos) = args.iter().position(|a| a == "--out") {
        out = args.get(pos + 1).cloned().unwrap_or(out);
    }
    let master = if beacon {
        master_seed_beacon()
    } else {
        master_seed()
    };
    let domain: &[u8] = if beacon {
        BEACON_DOMAIN
    } else {
        b"ksum-dtable/fixture/v1"
    };
    let curves: &[(u32, u64, u64, u64)] = if beacon { BEACON_CURVES } else { L1_CURVES };
    let master_hex: String = master.iter().map(|b| format!("{b:02x}")).collect();
    // --only-k <bits>: run a single size (amendment v2: the 44-bit cells
    // without re-running the frozen v1 matrix; artifacts are never
    // overwritten by a re-run of a completed cell).
    let only_k: Option<u32> = args
        .iter()
        .position(|a| a == "--only-k")
        .and_then(|pos| args.get(pos + 1))
        .and_then(|v| v.parse().ok());
    // Beacon amendment v2: --only-rep <r[,r...]> restricts the replicate
    // set and --max-attempts <n> raises the frozen cap for explicitly
    // re-run cells. Defaults are the frozen constants; every existing
    // invocation behaves identically (checked: the v1 manifest regenerates
    // byte-identically and the test suite passes with these changes).
    let only_reps: Vec<u8> = args
        .iter()
        .position(|a| a == "--only-rep")
        .and_then(|pos| args.get(pos + 1))
        .map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
        .unwrap_or_default();
    let max_attempts: u64 = args
        .iter()
        .position(|a| a == "--max-attempts")
        .and_then(|pos| args.get(pos + 1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(MAX_ATTEMPTS);

    if args.iter().any(|a| a == "--manifest-only") {
        let fixtures: Vec<Value> = curves
            .iter()
            .flat_map(|&(k, p, _b, _r)| {
                REPS.iter().map(move |&rep| {
                    let fixture = fixture_seed(&master, domain, p, k as u8, rep);
                    json!({
                        "size_bits": k, "p": p.to_string(), "replicate": rep,
                        "fixture_seed": fixture.to_string(),
                        "dtable_walk_seed": (fixture ^ DTABLE_STREAM).to_string(),
                        "fullprobe_walk_seed": (fixture ^ FPROBE_STREAM).to_string(),
                    })
                })
            })
            .collect();
        let manifest = json!({
            "study_id": if beacon { BEACON_STUDY } else { STUDY },
            "protocol": if beacon {
                "research/ksum_dtable_t2_beacon_20261210/PROTOCOL.md"
            } else {
                "research/ksum_oracle_round_20261209/PROTOCOL.md"
            },
            "protocol_version": if beacon { "beacon-v1" } else { PROTOCOL_VERSION },
            "master_seed": master_hex,
            "master_seed_definition": if beacon {
                "SHA-256 of UTF-8 'isogeny-labs/crypto/ksum-dtable/beacon/v1/e147c81d7688589e5f5e2cf2636b88fe1b254151' (the commit that froze the six-size fit)"
            } else {
                "SHA-256 of UTF-8 'isogeny-labs/crypto/ksum-dtable/2026-12-09/v1'"
            },
            "fixture_seed_derivation": format!(
                "big-endian first 8 bytes of SHA-256('{}' || 0x00 || master32 || p u64 BE || k u8 || rep u8)",
                String::from_utf8(domain.to_vec()).unwrap()
            ),
            "residual_streams": {
                "declaration": "arm-specific independent streams (PROTOCOL.md §4); the target/d-sidecar seed is shared",
                "dtable_walk_seed": "fixture ^ 0x0d7ab1e2a1b2c301",
                "fullprobe_walk_seed": "fixture ^ 0x0d7ab1e2a1b2c302",
                "engine": "ec_ic_graph walk pattern: state = walk_seed ^ 0x9e3779b97f4a7c15; xorshift restarts; WALKS=2; BLOCK=1024; restart_every=16384",
            },
            "target_sidecar": "d_true = splitmix64(fixture) mod (r-1) + 1; Q = [d_true]G (validation-only)",
            "curves": curves.iter().map(|&(k, p, b, r)| json!({"size_bits": k, "p": p.to_string(), "b": b.to_string(), "r": r.to_string(), "equation": if b == 40 { "y^2 = x^3 - 3x + 40" } else { "y^2 = x^3 - 3x + b (ladder fallback, amendment v2)" }})).collect::<Vec<_>>(),
            "base_sizes": "dtable: round((18r)^(1/7)); fullprobe: round((1.5r)^(1/3)) at beta=1/3 and round(r^(1/5)) at beta=1/5 (PROTOCOL.md §3)",
            "fixtures": fixtures,
            "frozen": if beacon {
                "2026-12-10, before any solve run (beacon-v1)"
            } else {
                "2026-12-09, before any solve run (v1); amendment v2 (2026-12-09) appends the 44-bit anchor curve and its three fixtures before their run — the v1 entries are unchanged"
            },
        });
        let path = format!("{out}/../seed-manifest.json");
        write_json(&path, &manifest);
        println!("{}", serde_json::to_string_pretty(&manifest).unwrap());
        return;
    }

    let mut cells: Vec<Value> = Vec::new();
    let mut all_verified = true;

    for &(k, p, b_coef, r_recorded) in curves {
        if let Some(ok) = only_k {
            if k != ok {
                continue;
            }
        }
        assert!(is_prime_u64(p), "recorded p not prime at {k} bits");
        let curve = Curve64::new(p, (p - 3) % p, b_coef, r_recorded);
        let (order, _) = curve_order_bsgs(&curve).expect("curve order");
        assert_eq!(order, r_recorded, "recorded order mismatch at {k} bits");
        // the a=-3, b=40 curve must actually have the recorded order
        eprintln!("k={k} p={p} r={r_recorded} (order verified)");

        for &rep in REPS {
            if !only_reps.is_empty() && !only_reps.contains(&rep) {
                continue;
            }
            let fixture = fixture_seed(&master, domain, p, k as u8, rep);
            let mut state = fixture;
            let d_true = (splitmix64(&mut state) % (r_recorded - 1)) + 1;
            // first x >= 2 that lifts (x=2 is not always a residue); the
            // factor base starts at x=2 too, so G may be fb[0] — harmless
            // (u_G is an unknown like any other, solved to 1).
            let mut gx = 2u64;
            let g = loop {
                if let Some(pt) = curve.lift_x(gx) {
                    break pt;
                }
                gx += 1;
            };
            let q = curve.scalar_mul(d_true, g).expect("target");
            let load0 = loadavg();
            // ── dtable arm at its own optimum ──
            let b_dt = b_dtable(r_recorded);
            let fb = build_base_x2(&curve, b_dt);
            assert_eq!(fb.len(), b_dt, "factor base too small at k={k}");
            let (s2, _s2_index, s2_adds) = build_signed_s2(&curve, &fb);
            let t_dt = Instant::now();
            let dtable = build_dtable(&curve, &s2);
            let dt_setup_ms = t_dt.elapsed().as_secs_f64() * 1e3;
            let mut cell = collect_and_solve(
                &curve,
                g,
                q,
                "dtable",
                &fb,
                &s2,
                &_s2_index,
                Some(&dtable),
                d_true,
                fixture ^ DTABLE_STREAM,
                max_attempts,
            );
            all_verified &= cell["verified_dg_eq_q"].as_bool().unwrap_or(false)
                && cell["d_agrees_sidecar"].as_bool().unwrap_or(false);
            cell["size_bits"] = json!(k);
            cell["p"] = json!(p.to_string());
            cell["r"] = json!(r_recorded.to_string());
            cell["replicate"] = json!(rep);
            cell["B"] = json!(b_dt);
            cell["s2_setup_adds"] = json!(s2_adds);
            cell["dtable_setup_adds"] = json!(dtable.adds);
            cell["dtable_entries"] = json!(dtable.entries);
            cell["dtable_collapsed"] = json!(dtable.collapsed);
            cell["dtable_degenerate"] = json!(dtable.degenerate);
            cell["dtable_setup_ms"] = json!(dt_setup_ms);
            cell["cold_total_adds"] =
                json!(s2_adds + dtable.adds + cell["attempts"].as_u64().unwrap_or(0));
            cell["loadavg"] = json!(load0);
            cell["rss_kb_after"] = json!(vmhwm_kb());
            cells.push(cell.clone());
            write_json(&format!("{out}/k{k}_rep{rep}_dtable.json"), &cell);
            eprintln!(
                "  [dtable] rep{rep} B={b_dt}: cold adds {} (s2 {} + d {} + walks {}), verified {}",
                cell["cold_total_adds"],
                s2_adds,
                dtable.adds,
                cell["attempts"],
                cell["verified_dg_eq_q"]
            );

            // ── fullprobe baseline (k=40: cited cross-study, PROTOCOL §3;
            // beacon mode is dtable-only, frozen in the beacon protocol) ──
            if k < 40 && !beacon {
                for (beta_name, b) in [
                    ("fp_b3", b_base3(r_recorded)),
                    ("fp_b5", b_base5(r_recorded)),
                ] {
                    let fb2 = build_base_x2(&curve, b);
                    assert_eq!(fb2.len(), b);
                    let (s2b, index_b, s2b_adds) = build_signed_s2(&curve, &fb2);
                    let mut cell2 = collect_and_solve(
                        &curve,
                        g,
                        q,
                        "fullprobe",
                        &fb2,
                        &s2b,
                        &index_b,
                        None,
                        d_true,
                        fixture ^ FPROBE_STREAM,
                        max_attempts,
                    );
                    all_verified &= cell2["verified_dg_eq_q"].as_bool().unwrap_or(false)
                        && cell2["d_agrees_sidecar"].as_bool().unwrap_or(false);
                    cell2["size_bits"] = json!(k);
                    cell2["p"] = json!(p.to_string());
                    cell2["r"] = json!(r_recorded.to_string());
                    cell2["replicate"] = json!(rep);
                    cell2["B"] = json!(b);
                    cell2["beta"] = json!(if beta_name == "fp_b3" { "1/3" } else { "1/5" });
                    cell2["s2_setup_adds"] = json!(s2b_adds);
                    cell2["cold_total_adds"] =
                        json!(s2b_adds + cell2["probe_checks"].as_u64().unwrap_or(0));
                    cell2["loadavg"] = json!(load0);
                    cell2["rss_kb_after"] = json!(vmhwm_kb());
                    cells.push(cell2.clone());
                    write_json(&format!("{out}/k{k}_rep{rep}_{beta_name}.json"), &cell2);
                    eprintln!(
                        "  [{beta_name}] rep{rep} B={b}: cold adds {} (setup {}, probes {}), verified {}",
                        cell2["cold_total_adds"], s2b_adds, cell2["probe_checks"],
                        cell2["verified_dg_eq_q"]
                    );
                }
            }
            eprintln!(
                "  rep{rep} done: RSS {} MB load {}",
                vmhwm_kb() / 1024,
                loadavg()
            );
        }
    }

    let summary = json!({
        "study_id": STUDY,
        "protocol_version": PROTOCOL_VERSION,
        "all_verified": all_verified,
        "cells": cells,
    });
    write_json(&format!("{out}/summary.json"), &summary);
    println!("{}", serde_json::to_string_pretty(&summary).unwrap());
    if !all_verified {
        std::process::exit(1);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crypto_lib::cryptanalysis::ec_ic_graph::find_prime_order_curve;
    use std::collections::HashSet;

    #[test]
    fn dtable_membership_matches_brute_force() {
        // Protocol control (b): the table's key set equals the exhaustive
        // S2s+S2s affine-key set under the same degenerate-skip rules, and
        // every stored witness re-sums to its key.
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("curve");
        let fb = build_base_x2(&curve, 12);
        let (s2, _idx, _adds) = build_signed_s2(&curve, &fb);
        let dt = build_dtable(&curve, &s2);
        let fp = &curve.fp;

        // exhaustive enumeration, mirroring the builder's degenerate rules
        let mut exhaustive: HashSet<u64> = HashSet::new();
        let n = s2.len();
        for u in 0..n {
            for v in u..n {
                let su = &s2[u];
                let sv = &s2[v];
                let dx = fp.sub(sv.x, su.x);
                if dx == 0 {
                    if su.y == sv.y && su.y != 0 {
                        let x2 = fp.mul(su.x, su.x);
                        let lam_num = fp.add(fp.add(fp.double(x2), x2), curve.a);
                        let lam = fp.mul(lam_num, fp.inv(fp.double(su.y)));
                        let x3 = fp.sub(fp.mul(lam, lam), fp.double(su.x));
                        exhaustive.insert(fp.from_mont(x3));
                    }
                    // else: sum is infinity or undefined — no affine key
                } else {
                    let lambda = fp.mul(fp.sub(sv.y, su.y), fp.inv(dx));
                    let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), su.x), sv.x);
                    exhaustive.insert(fp.from_mont(x3));
                }
            }
        }

        let mut table_keys: HashSet<u64> = HashSet::new();
        for slot in 0..dt.capacity {
            let x = dt.slots[2 * slot];
            if x != DT_EMPTY {
                table_keys.insert(x);
            }
        }
        assert_eq!(table_keys, exhaustive, "table key set != brute force");

        // every stored witness re-sums to its key
        let mut checked = 0;
        for slot in 0..dt.capacity {
            let x = dt.slots[2 * slot];
            if x == DT_EMPTY {
                continue;
            }
            let val = dt.slots[2 * slot + 1];
            let u = (val & 0xffff_ffff) as usize;
            let v = (val >> 32) as usize;
            let sum = curve
                .add(
                    Affine {
                        x: s2[u].x,
                        y: s2[u].y,
                    },
                    Affine {
                        x: s2[v].x,
                        y: s2[v].y,
                    },
                )
                .expect("witness sums");
            assert_eq!(fp.from_mont(sum.x), x);
            checked += 1;
            if checked >= 512 {
                break;
            }
        }
        assert!(checked > 0);
    }

    #[test]
    fn dtable_and_fullprobe_e2e_recover_planted_d() {
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("curve");
        let mut gx = 2u64;
        let g = loop {
            if let Some(pt) = curve.lift_x(gx) {
                break pt;
            }
            gx += 1;
        };
        let d_true = 12345u64 % curve.n;
        let q = curve.scalar_mul(d_true, g).expect("target");
        let fb = build_base_x2(&curve, 12);
        let (s2, idx, _adds) = build_signed_s2(&curve, &fb);
        let dt = build_dtable(&curve, &s2);

        let r1 = collect_and_solve(
            &curve,
            g,
            q,
            "dtable",
            &fb,
            &s2,
            &idx,
            Some(&dt),
            d_true,
            7 ^ DTABLE_STREAM,
            MAX_ATTEMPTS,
        );
        assert!(r1["verified_dg_eq_q"].as_bool().unwrap_or(false), "{r1}");
        assert!(r1["d_agrees_sidecar"].as_bool().unwrap_or(false), "{r1}");
        assert_eq!(r1["sign_mismatches"], json!(0), "{r1}");

        let r2 = collect_and_solve(
            &curve,
            g,
            q,
            "fullprobe",
            &fb,
            &s2,
            &idx,
            None,
            d_true,
            7 ^ FPROBE_STREAM,
            MAX_ATTEMPTS,
        );
        assert!(r2["verified_dg_eq_q"].as_bool().unwrap_or(false), "{r2}");
        assert!(r2["d_agrees_sidecar"].as_bool().unwrap_or(false), "{r2}");
        assert_eq!(r2["sign_mismatches"], json!(0), "{r2}");
    }
}
