//! Pair-table MITM index calculus on generated j=0 curves (u64, <= 40 bits).
//!
//! Factor base: the first B points by x. Pair table: x(P_i + P_j) for i <= j.
//! Relations: walk kG and look up x(kG); a hit gives log P_i + log P_j = ±k.
//! Linear algebra over F_n; verify every base log; descend a known target.
//! Work is counted in group additions plus one unit per LA field operation.

use crate::{gen_j0, Curve};
use num_bigint::BigUint;
use std::collections::HashMap;

fn mm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn pw(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 { r = mm(r, a, p); }
        a = mm(a, a, p);
        e >>= 1;
    }
    r
}
fn inv(a: u64, p: u64) -> u64 { pw(a, p - 2, p) }

fn add(p1: Option<(u64, u64)>, p2: Option<(u64, u64)>, a: u64, p: u64) -> Option<(u64, u64)> {
    let Some((x1, y1)) = p1 else { return p2; };
    let Some((x2, y2)) = p2 else { return p1; };
    let lam = if x1 == x2 {
        if (y1 + y2) % p == 0 { return None; }
        mm((3 * mm(x1, x1, p) + a) % p, inv((2 * y1) % p, p), p)
    } else {
        mm((y2 + p - y1) % p, inv((x2 + p - x1) % p, p), p)
    };
    let x3 = (mm(lam, lam, p) + 2 * p - x1 - x2) % p;
    let y3 = (mm(lam, (x1 + p - x3) % p, p) + p - y1) % p;
    Some((x3, y3))
}
fn mul(k: u64, pt: Option<(u64, u64)>, a: u64, p: u64) -> Option<(u64, u64)> {
    let mut r = None;
    let mut q = pt;
    let mut e = k;
    while e > 0 {
        if e & 1 == 1 { r = add(r, q, a, p); }
        q = add(q, q, a, p);
        e >>= 1;
    }
    r
}
fn u64_of(x: &BigUint) -> Option<u64> {
    let d = x.to_u64_digits();
    if d.len() <= 1 { Some(d.first().copied().unwrap_or(0)) } else { None }
}

struct C { p: u64, a: u64, b: u64, n: u64, g: (u64, u64) }

pub fn semaev(bits: u32) -> Option<String> {
    let big = gen_j0(bits)?;
    let c = C {
        p: u64_of(&big.p)?,
        a: u64_of(&big.a)?,
        b: u64_of(&big.b)?,
        n: u64_of(&big.n)?,
        g: (u64_of(&big.g.0)?, u64_of(&big.g.1)?),
    };
    let bsize = 1usize << (bits / 3).max(4);
    let mut base: Vec<(u64, u64)> = Vec::with_capacity(bsize);
    let mut xmap: HashMap<u64, usize> = HashMap::with_capacity(bsize);
    let mut x = 1u64;
    while base.len() < bsize && x < c.p {
        let rhs = (mm(mm(x, x, c.p), x, c.p) + c.b) % c.p;
        let y = pw(rhs, (c.p + 1) / 4, c.p);
        if mm(y, y, c.p) == rhs {
            xmap.insert(x, base.len());
            base.push((x, y));
        }
        x += 1;
    }
    if base.len() < bsize { return None; }

    // S_3(x1,x2,X) = a2 X^2 + a1 X + a0, A = 0.
    let roots = |x1: u64, x2: u64| -> Vec<u64> {
        if x1 == x2 { return Vec::new(); }
        let p = c.p;
        let a2 = mm((x1 + p - x2) % p, (x1 + p - x2) % p, p);
        let s12 = (x1 + x2) % p;
        let prod = mm(x1, x2, p);
        let t = (mm(s12, prod, p) + 2 * c.b) % p;
        let a1 = (p - (2 * t) % p) % p;
        let a0 = (mm(prod, prod, p) + p - mm((4 * c.b) % p, s12, p)) % p;
        let disc = (mm(a1, a1, p) + p - (4 * mm(a2, a0, p)) % p) % p;
        if disc == 0 {
            let inv2a = inv((2 * a2) % p, p);
            return vec![mm((p - a1) % p, inv2a, p)];
        }
        if pw(disc, (p - 1) / 2, p) != 1 { return Vec::new(); }
        let s = pw(disc, (p + 1) / 4, p);
        let inv2a = inv((2 * a2) % p, p);
        vec![mm((p - a1 + s) % p, inv2a, p),
             mm((p - a1 + p - s) % p, inv2a, p)]
    };

    let need = 8 * bsize;
    let max_trials = (2000u128 * c.n as u128 / (bsize as u128 * bsize as u128)) as u64;
    let mut rows: Vec<(u16, u16, u64)> = Vec::with_capacity(need);
    let mut r = Some(c.g);
    let mut k = 1u64 % c.n;
    let mut trials = 0u64;
    let mut solves = 0u64;
    while rows.len() < need && trials < max_trials {
        if let Some((rx, ry)) = r {
            for i in 0..bsize {
                for &x3 in roots(base[i].0, rx).iter() {
                    solves += 1;
                    let Some(&l) = xmap.get(&x3) else { continue };
                    let s = add(add(Some(base[i]), Some((rx, ry)), c.a, c.p), Some(base[l]), c.a, c.p);
                    if s.is_some() { continue; }
                    rows.push((i as u16, l as u16, (c.n - k) % c.n));
                    if rows.len() >= need { break; }
                }
                if rows.len() >= need { break; }
            }
        }
        r = add(r, Some(c.g), c.a, c.p);
        k = (k + 1) % c.n;
        trials += 1;
    }
    if rows.len() < need {
        return Some(format!("semaev bits={bits} B={bsize} relations={}/{need} trials={trials} FAILED(relations)", rows.len()));
    }

    let cols = bsize + 1;
    let mut m: Vec<Vec<u64>> = rows.iter().map(|&(i, l, rhs)| {
        let mut row = vec![0u64; cols];
        row[i as usize] = 1;
        row[l as usize] = (row[l as usize] + 1) % c.n;
        row[bsize] = rhs;
        row
    }).collect();
    let mut rank = 0usize;
    let mut pivots = Vec::new();
    let mut la_ops = 0u64;
    for col in 0..bsize {
        if rank >= m.len() { break; }
        let Some(pr) = (rank..m.len()).find(|&rr| m[rr][col] != 0) else { continue };
        m.swap(rank, pr);
        let invp = inv(m[rank][col], c.n);
        for cc in col..cols { m[rank][cc] = mm(m[rank][cc], invp, c.n); la_ops += 1; }
        for rr in 0..m.len() {
            if rr == rank { continue; }
            let f = m[rr][col];
            if f == 0 { continue; }
            for cc in col..cols {
                m[rr][cc] = (m[rr][cc] + c.n - mm(f, m[rank][cc], c.n)) % c.n;
                la_ops += 1;
            }
        }
        pivots.push(col);
        rank += 1;
        if rank == bsize { break; }
    }
    if rank < bsize {
        return Some(format!("semaev bits={bits} B={bsize} rank={rank}/{bsize} trials={trials} FAILED(rank)"));
    }
    let mut logs = vec![0u64; bsize];
    for (rr, &col) in pivots.iter().enumerate() { logs[col] = m[rr][bsize]; }
    let mut verified = 0usize;
    for (i, &(bx, by)) in base.iter().enumerate() {
        if mul(logs[i], Some(c.g), c.a, c.p) == Some((bx, by)) { verified += 1; }
    }

    let q = mul(0x9E37_79B9u64 % c.n, Some(c.g), c.a, c.p).unwrap();
    let mut desc_trials = 0u64;
    let mut desc_solves = 0u64;
    let mut got = false;
    let mut rr = Some(q);
    let mut cc = 0u64;
    'desc: while desc_trials < max_trials {
        if let Some((qx, qy)) = rr {
            for i in 0..bsize {
                for &x3 in roots(base[i].0, qx).iter() {
                    desc_solves += 1;
                    let Some(&l) = xmap.get(&x3) else { continue };
                    let s = add(add(Some(base[i]), Some((qx, qy)), c.a, c.p), Some(base[l]), c.a, c.p);
                    if s.is_some() { continue; }
                    let lval = (c.n as i128 - cc as i128 - logs[i] as i128 - logs[l] as i128)
                        .rem_euclid(c.n as i128) as u64;
                    if mul(lval, Some(c.g), c.a, c.p) == Some(q) { got = true; break 'desc; }
                }
            }
        }
        rr = add(rr, Some(c.g), c.a, c.p);
        cc += 1;
        desc_trials += 1;
    }

    let work = 10 * (solves + desc_solves) + la_ops + trials + desc_trials;
    let s = work as f64 / (c.n as f64).sqrt();
    Some(format!(
        "semaev bits={bits} B={bsize} n={} trials={trials} solves={solves} la_ops={la_ops} rank={rank} verified={verified}/{bsize} desc_trials={desc_trials} desc_solves={desc_solves} desc_ok={got} work={work} s={s:.3}",
        c.n
    ))
}

pub fn ksum(bits: u32) -> Option<String> {
    let big = gen_j0(bits)?;
    let c = C {
        p: u64_of(&big.p)?,
        a: u64_of(&big.a)?,
        b: u64_of(&big.b)?,
        n: u64_of(&big.n)?,
        g: (u64_of(&big.g.0)?, u64_of(&big.g.1)?),
    };
    let bsize = 1usize << (bits / 3).max(4);
    let mut base: Vec<(u64, u64)> = Vec::with_capacity(bsize);
    let mut x = 1u64;
    while base.len() < bsize && x < c.p {
        let rhs = (mm(mm(x, x, c.p), x, c.p) + c.b) % c.p;
        let y = pw(rhs, (c.p + 1) / 4, c.p);
        if mm(y, y, c.p) == rhs { base.push((x, y)); }
        x += 1;
    }
    if base.len() < bsize { return None; }

    let mut pair_adds = 0u64;
    let mut table: HashMap<u64, (u16, u16)> = HashMap::with_capacity(bsize * bsize / 2);
    for i in 0..bsize {
        for j in i..bsize {
            pair_adds += 1;
            if let Some((sx, _)) = add(Some(base[i]), Some(base[j]), c.a, c.p) {
                table.entry(sx).or_insert((i as u16, j as u16));
            }
        }
    }

    let need = 8 * bsize;
    let max_trials = (40u128 * c.n as u128 / (bsize as u128 * bsize as u128)) as u64;
    let mut rows: Vec<(u16, u16, u16, u64)> = Vec::with_capacity(need);
    let mut r = Some(c.g);
    let mut k = 1u64 % c.n;
    let mut trials = 0u64;
    while rows.len() < need && trials < max_trials {
        if let Some((rx, ry)) = r {
            for l in 0..bsize {
                let neg = (base[l].0, (c.p - base[l].1) % c.p);
                let Some((sx, sy)) = add(Some((rx, ry)), Some(neg), c.a, c.p) else { continue };
                let Some(&(i, j)) = table.get(&sx) else { continue };
                let Some((px, py)) = add(Some(base[i as usize]), Some(base[j as usize]), c.a, c.p) else { continue };
                if px != sx { continue; }
                if py != sy { continue; }
                rows.push((i, j, l as u16, k));
                if rows.len() >= need { break; }
            }
        }
        r = add(r, Some(c.g), c.a, c.p);
        k = (k + 1) % c.n;
        trials += 1;
    }
    if rows.len() < need {
        return Some(format!("ksum bits={bits} B={bsize} relations={}/{need} trials={trials} FAILED(relations)", rows.len()));
    }

    let cols = bsize + 1;
    let mut m: Vec<Vec<u64>> = rows.iter().map(|&(i, j, l, rhs)| {
        let mut row = vec![0u64; cols];
        row[i as usize] = (row[i as usize] + 1) % c.n;
        row[j as usize] = (row[j as usize] + 1) % c.n;
        row[l as usize] = (row[l as usize] + 1) % c.n;
        row[bsize] = rhs;
        row
    }).collect();
    let mut rank = 0usize;
    let mut pivots = Vec::new();
    let mut la_ops = 0u64;
    for col in 0..bsize {
        if rank >= m.len() { break; }
        let Some(pr) = (rank..m.len()).find(|&rr| m[rr][col] != 0) else { continue };
        m.swap(rank, pr);
        let invp = inv(m[rank][col], c.n);
        for cc in col..cols { m[rank][cc] = mm(m[rank][cc], invp, c.n); la_ops += 1; }
        for rr in 0..m.len() {
            if rr == rank { continue; }
            let f = m[rr][col];
            if f == 0 { continue; }
            for cc in col..cols {
                m[rr][cc] = (m[rr][cc] + c.n - mm(f, m[rank][cc], c.n)) % c.n;
                la_ops += 1;
            }
        }
        pivots.push(col);
        rank += 1;
        if rank == bsize { break; }
    }
    if rank < bsize {
        return Some(format!("ksum bits={bits} B={bsize} rank={rank}/{bsize} trials={trials} FAILED(rank)"));
    }
    let mut logs = vec![0u64; bsize];
    for (rr, &col) in pivots.iter().enumerate() { logs[col] = m[rr][bsize]; }
    let mut verified = 0usize;
    for (i, &(bx, by)) in base.iter().enumerate() {
        if mul(logs[i], Some(c.g), c.a, c.p) == Some((bx, by)) { verified += 1; }
    }

    let q = mul(0x9E37_79B9u64 % c.n, Some(c.g), c.a, c.p).unwrap();
    let mut desc_trials = 0u64;
    let mut desc_lookups = 0u64;
    let mut got = false;
    let mut rr = Some(q);
    let mut cc = 0u64;
    'desc: while desc_trials < max_trials {
        if let Some((qx, qy)) = rr {
            for l in 0..bsize {
                desc_lookups += 1;
                let neg = (base[l].0, (c.p - base[l].1) % c.p);
                let Some((sx, sy)) = add(Some((qx, qy)), Some(neg), c.a, c.p) else { continue };
                let Some(&(i, j)) = table.get(&sx) else { continue };
                let Some((px, py)) = add(Some(base[i as usize]), Some(base[j as usize]), c.a, c.p) else { continue };
                if px != sx { continue; }
                if py != sy { continue; }
                let lval = (logs[i as usize] as i128
                    + logs[j as usize] as i128
                    + logs[l] as i128
                    - cc as i128).rem_euclid(c.n as i128) as u64;
                if mul(lval, Some(c.g), c.a, c.p) == Some(q) { got = true; break 'desc; }
            }
        }
        rr = add(rr, Some(c.g), c.a, c.p);
        cc += 1;
        desc_trials += 1;
    }

    let work = pair_adds + trials * bsize as u64 + la_ops + desc_lookups;
    let s = work as f64 / (c.n as f64).sqrt();
    Some(format!(
        "ksum bits={bits} B={bsize} n={} pair_adds={pair_adds} trials={trials} la_ops={la_ops} rank={rank} verified={verified}/{bsize} desc_trials={desc_trials} desc_ok={got} work={work} s={s:.3}",
        c.n
    ))
}

pub fn bsgs(bits: u32) -> Option<String> {
    use std::time::Instant;
    let big = gen_j0(bits)?;
    let c = C {
        p: u64_of(&big.p)?,
        a: u64_of(&big.a)?,
        b: u64_of(&big.b)?,
        n: u64_of(&big.n)?,
        g: (u64_of(&big.g.0)?, u64_of(&big.g.1)?),
    };
    let t = Instant::now();
    let m = (c.n as f64).sqrt().ceil() as u64 + 1;
    let g = Some(c.g);
    let mut table: HashMap<(u64, u64), u64> = HashMap::with_capacity(m as usize);
    let mut p = g;
    let mut baby = 0u64;
    for j in 0..m {
        if let Some((x, y)) = p { table.entry((x, y)).or_insert(j + 1); }
        p = add(p, g, c.a, c.p);
        baby += 1;
    }
    let mg = mul(m, g, c.a, c.p).unwrap();
    let neg = (mg.0, (c.p - mg.1) % c.p);
    let d = 0x9E37_79B9u64 % c.n;
    let q = mul(d, g, c.a, c.p).unwrap();
    let mut r = Some(q);
    let mut giant = 0u64;
    let mut found = None;
    while giant <= m {
        if let Some((x, y)) = r {
            if let Some(&j) = table.get(&(x, y)) {
                let xlog = (giant * m + j) % c.n;
                if mul(xlog, g, c.a, c.p) == Some(q) { found = Some(xlog); break; }
            }
        }
        r = add(r, Some(neg), c.a, c.p);
        giant += 1;
    }
    let mul_cost = 2 * (64 - m.leading_zeros() as u64);
    let work = baby + mul_cost + giant;
    let s = work as f64 / (c.n as f64).sqrt();
    Some(format!(
        "bsgs bits={bits} m={m} n={} baby={baby} giant={giant} work={work} s={s:.3} found={} seconds={:.3}",
        c.n, found.is_some(), t.elapsed().as_secs_f64()
    ))
}

pub fn mitm(bits: u32) -> Option<String> {
    mitm_hw(bits, None)
}

pub fn mitm_hw(bits: u32, hw: Option<u32>) -> Option<String> {
    let big = gen_j0(bits)?;
    let c = C {
        p: u64_of(&big.p)?,
        a: u64_of(&big.a)?,
        b: u64_of(&big.b)?,
        n: u64_of(&big.n)?,
        g: (u64_of(&big.g.0)?, u64_of(&big.g.1)?),
    };
    let bsize = 1usize << (bits / 3).max(4);
    assert_eq!(mul(1, Some(c.g), c.a, c.p), Some(c.g), "u64 mul 1");
    assert_eq!(mul(2, Some(c.g), c.a, c.p), add(Some(c.g), Some(c.g), c.a, c.p), "u64 mul 2");
    assert_eq!(mul(c.n, Some(c.g), c.a, c.p), None, "u64 mul n");
    let mut base: Vec<(u64, u64)> = Vec::with_capacity(bsize);
    let mut x = 1u64;
    while base.len() < bsize && x < c.p {
        if let Some(w) = hw {
            if x.count_ones() > w { x += 1; continue; }
        }
        let rhs = (mm(mm(x, x, c.p), x, c.p) + c.b) % c.p;
        let y = pw(rhs, (c.p + 1) / 4, c.p);
        if mm(y, y, c.p) == rhs {
            base.push((x, y));
        }
        x += 1;
    }
    if base.len() < bsize { return None; }
    let b = bsize as u16;

    let mut pair_adds = 0u64;
    let mut table: HashMap<u64, (u16, u16)> = HashMap::with_capacity(bsize * bsize / 2);
    for i in 0..bsize {
        for j in i..bsize {
            pair_adds += 1;
            if let Some((sx, _)) = add(Some(base[i]), Some(base[j]), c.a, c.p) {
                table.entry(sx).or_insert((i as u16, j as u16));
            }
        }
    }

    let extra = 4 * bsize;
    let need = bsize + extra;
    let max_trials = (100u128 * c.n as u128 / bsize as u128) as u64;
    let mut rows: Vec<(u16, u16, u64)> = Vec::with_capacity(need);
    let mut r = Some(c.g);
    let mut k = 1u64 % c.n;
    let mut trials = 0u64;
    while (rows.len() < need) && trials < max_trials {
        if let Some((rx, ry)) = r {
            if let Some(&(i, j)) = table.get(&rx) {
                if let Some((sx, sy)) = add(Some(base[i as usize]), Some(base[j as usize]), c.a, c.p) {
                    if sx == rx {
                        let rhs = if sy == ry { k } else { (c.n - k) % c.n };
                        rows.push((i, j, rhs));
                    }
                }
            }
        }
        r = add(r, Some(c.g), c.a, c.p);
        k = (k + 1) % c.n;
        trials += 1;
    }
    if rows.len() < need { return Some(format!("bits={bits} B={bsize} relations={}/{need} trials={trials} FAILED(no rank data)", rows.len())); }

    // Dense Gaussian elimination over F_n: columns 0..B-1, last column = RHS.
    let cols = bsize + 1;
    let mut m: Vec<Vec<u64>> = rows.iter().map(|&(i, j, rhs)| {
        let mut row = vec![0u64; cols];
        row[i as usize] = (row[i as usize] + 1) % c.n;
        row[j as usize] = (row[j as usize] + 1) % c.n;
        row[bsize] = rhs;
        row
    }).collect();
    let mut rank = 0usize;
    let mut pivots: Vec<usize> = Vec::new();
    let mut la_ops = 0u64;
    for col in 0..bsize {
        if rank >= m.len() { break; }
        let mut piv = None;
        for rr in rank..m.len() {
            if m[rr][col] != 0 { piv = Some(rr); break; }
        }
        let Some(pr) = piv else { continue };
        m.swap(rank, pr);
        let invp = inv(m[rank][col], c.n);
        for cc in col..cols { m[rank][cc] = mm(m[rank][cc], invp, c.n); la_ops += 1; }
        for rr in 0..m.len() {
            if rr == rank { continue; }
            let f = m[rr][col];
            if f == 0 { continue; }
            for cc in col..cols {
                m[rr][cc] = (m[rr][cc] + c.n - mm(f, m[rank][cc], c.n)) % c.n;
                la_ops += 1;
            }
        }
        pivots.push(col);
        rank += 1;
        if rank == bsize { break; }
    }
    if rank < bsize { return Some(format!("bits={bits} B={bsize} rank={rank}/{bsize} trials={trials} FAILED(rank)", )); }

    let one = BigUint::from(1u32);
    let _ = one;
    let mut logs = vec![0u64; bsize];
    for (rr, &col) in pivots.iter().enumerate() { logs[col] = m[rr][bsize]; }

    // Verify every base log against the curve.
    let mut verified = 0usize;
    for (i, &(bx, by)) in base.iter().enumerate() {
        if mul(logs[i], Some(c.g), c.a, c.p) == Some((bx, by)) { verified += 1; }
    }

    // Descend a non-trivial target Q = dG.
    let q = mul(0x9E37_79B9u64 % c.n, Some(c.g), c.a, c.p).unwrap();
    let mut desc_trials = 0u64;
    let mut got = None;
    let mut rr = Some(q);
    let mut cc = 0u64;
    while desc_trials < max_trials {
        if let Some((rx, ry)) = rr {
            if let Some(&(i, j)) = table.get(&rx) {
                if let Some((sx, sy)) = add(Some(base[i as usize]), Some(base[j as usize]), c.a, c.p) {
                    if sx == rx {
                        let sign = if sy == ry { 1i128 } else { -1 };
                        let l = (logs[i as usize] as i128 + sign * logs[j as usize] as i128
                                 - sign * cc as i128).rem_euclid(c.n as i128) as u64;
                        if mul(l, Some(c.g), c.a, c.p) == Some(q) { got = Some(l); break; }
                    }
                }
            }
        }
        rr = add(rr, Some(c.g), c.a, c.p);
        cc += 1;
        desc_trials += 1;
    }

    let work = pair_adds + trials + la_ops + desc_trials;
    let s = work as f64 / (c.n as f64).sqrt();
    Some(format!(
        "bits={bits} B={bsize} n={} pair_adds={pair_adds} trials={trials} la_ops={la_ops} rank={rank} verified={verified}/{bsize} desc_trials={desc_trials} desc_ok={} work={work} s={s:.3}",
        c.n, got.is_some()
    ))
}
