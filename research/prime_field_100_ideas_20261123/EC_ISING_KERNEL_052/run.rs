//! Exact quadratic energy for a nonzero EC relation-kernel vector over F_11.
//! The Metropolis arm is a bounded optimizer control, not a scaling claim.

type Pt = Option<(i64, i64)>;
const P: i64 = 7;
const R: i64 = 11;
const G: Pt = Some((1, 1));
const F1: Pt = Some((2, 3));
const Q: Pt = Some((3, 1));
const SEEDS: u64 = 64;
const CAP: usize = 256;

fn m(x: i64, p: i64) -> i64 { x.rem_euclid(p) }
fn inv(x: i64, p: i64) -> i64 {
    (1..p).find(|&y| m(x * y, p) == 1).expect("nonzero field element")
}
fn add(a: Pt, b: Pt) -> Pt {
    match (a, b) {
        (None, x) | (x, None) => x,
        (Some((x, y)), Some((u, v))) => {
            if x == u && m(y + v, P) == 0 { return None; }
            let slope = if x == u {
                m((3 * x * x + 1) * inv(2 * y, P), P)
            } else {
                m((v - y) * inv(u - x, P), P)
            };
            let z = m(slope * slope - x - u, P);
            Some((z, m(slope * (x - z) - y, P)))
        }
    }
}
fn mul(mut k: i64, mut p: Pt) -> Pt {
    let mut out = None;
    while k > 0 {
        if k & 1 == 1 { out = add(out, p); }
        p = add(p, p);
        k >>= 1;
    }
    out
}
fn valid(p: Pt) -> bool {
    p.is_none_or(|(x, y)| m(y * y - x * x * x - x - 6, P) == 0)
}
fn next(s: &mut u64) -> u64 {
    *s ^= *s << 13;
    *s ^= *s >> 7;
    *s ^= *s << 17;
    *s
}
fn rank_two(a: [i64; 3], b: [i64; 3]) -> bool {
    (0..3).any(|i| ((i + 1)..3).any(|j| m(a[i] * b[j] - a[j] * b[i], R) != 0))
}

// One-hot x0,x1 and binary signed quotient slacks define a 27-bit QUBO.
fn encode(x0: i64, x1: i64, z1: i64, z2: i64) -> u32 {
    (1_u32 << x0) | (1_u32 << (11 + x1)) | ((z1 as u32) << 22) | ((z2 as u32) << 24)
}
fn qubo(bits: u32) -> i64 {
    let u = bits & ((1 << 11) - 1);
    let v = (bits >> 11) & ((1 << 11) - 1);
    let x0: i64 = (0..11).filter(|&i| u & (1 << i) != 0).sum();
    let x1: i64 = (0..11).filter(|&i| v & (1 << i) != 0).sum();
    let z1 = ((bits >> 22) & 3) as i64;
    let z2 = ((bits >> 24) & 7) as i64;
    let e1 = x0 - 2 * x1 + 1 - 11 * (z1 - 2);
    let e2 = -7 * x1 + 2 - 11 * (z2 - 6);
    let one_hot_u = u.count_ones() as i64 - 1;
    let one_hot_v = v.count_ones() as i64 - 1;
    e1 * e1 + e2 * e2 + 1000 * (one_hot_u * one_hot_u + one_hot_v * one_hot_v)
}
fn energy(x0: i64, x1: i64, z1: i64, z2: i64) -> i64 {
    qubo(encode(x0, x1, z1, z2))
}
fn draw(s: &mut u64, n: u64) -> i64 { (next(s) % n) as i64 }

fn main() {
    let points: Vec<Pt> = std::iter::once(None)
        .chain((0..P).flat_map(|x| (0..P).map(move |y| Some((x, y)))).filter(|&q| valid(q)))
        .collect();
    assert_eq!(points.len(), R as usize);
    assert_eq!(mul(R, G), None);
    assert_eq!(mul(9, G), F1);
    assert_eq!(mul(5, G), Q);
    let base = [G, F1];
    let mut rows: Vec<([i64; 3], i64, i64, usize, usize, Pt)> = Vec::new();
    'outer: for a in 0..R {
        for b in 1..R {
            let target = add(mul(a, G), mul(b, Q));
            for i in 0..2 {
                for j in i..2 {
                    if target != add(base[i], base[j]) { continue; }
                    let c0 = i64::from(i == 0) + i64::from(j == 0);
                    let c1 = i64::from(i == 1) + i64::from(j == 1);
                    let row = [c1, -b, c0 - a];
                    if rows.first().is_none_or(|r| rank_two(r.0, row)) {
                        rows.push((row, a, b, i, j, target));
                        if rows.len() == 2 { break 'outer; }
                    }
                }
            }
        }
    }
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0].0, [1, -2, 1]);
    assert_eq!(rows[1].0, [0, -7, 2]);
    for (i, (row, a, b, f, g, point)) in rows.iter().enumerate() {
        assert_eq!(*point, add(base[*f], base[*g]));
        assert_eq!(m(row[0] * 9 + row[1] * 5 + row[2], R), 0);
        println!("row={i} a={a} b={b} base_pair=({f},{g}) point={point:?} h={row:?}");
    }
    // H = [1,-2,1; 0,-7,2]. Its normalized kernel H[x0,x1,1]=0
    // has the unique solution (9,5,1) over F_11.
    let x1 = m(2 * inv(7, R), R);
    let x0 = m(2 * x1 - 1, R);
    assert_eq!((x0, x1), (9, 5));
    assert_eq!(mul(x0, G), F1);
    assert_eq!(mul(x1, G), Q);
    let mut zeros = 0;
    let mut second = i64::MAX;
    for u in 0..11 {
        for v in 0..11 {
            for z1 in 0..4 {
                for z2 in 0..8 {
                    let e = energy(u, v, z1, z2);
                    if e == 0 {
                        zeros += 1;
                        assert_eq!((u, v, z1, z2), (9, 5, 2, 3));
                    } else { second = second.min(e); }
                }
            }
        }
    }
    assert_eq!(zeros, 1);
    println!("qubo_bits=27 normalized_kernel=[9,5,1] valid_states=3872 zero_states={zeros} smallest_positive_energy={second} point_checks=true");

    let mut anneal_hits = 0;
    let mut uniform_hits = 0;
    let mut anneal_evals = 0;
    let mut uniform_evals = 0;
    for seed_index in 0..SEEDS {
        let mut s = 0x5200_2026_1128_0001_u64 ^ seed_index.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        let mut state = (draw(&mut s, 11), draw(&mut s, 11), draw(&mut s, 4), draw(&mut s, 8));
        let mut current = energy(state.0, state.1, state.2, state.3);
        anneal_evals += 1;
        let mut hit = current == 0;
        for step in 0..CAP {
            if hit { break; }
            let mut proposal = state;
            let axis = draw(&mut s, 4);
            let delta = if draw(&mut s, 2) == 0 { -1 } else { 1 };
            match axis {
                0 => proposal.0 = m(proposal.0 + delta, 11),
                1 => proposal.1 = m(proposal.1 + delta, 11),
                2 => proposal.2 = m(proposal.2 + delta, 4),
                _ => proposal.3 = m(proposal.3 + delta, 8),
            }
            let candidate = energy(proposal.0, proposal.1, proposal.2, proposal.3);
            anneal_evals += 1;
            let temperature = 1.0 + 49.0 * (CAP - 1 - step) as f64 / (CAP - 1) as f64;
            let accept = candidate <= current || {
                let uniform = (next(&mut s) as f64) / (u64::MAX as f64);
                uniform < (-(candidate - current) as f64 / temperature).exp()
            };
            if accept { state = proposal; current = candidate; }
            hit = current == 0;
        }
        anneal_hits += u64::from(hit);
        let mut t = 0x5200_2026_1128_8001_u64 ^ seed_index.wrapping_mul(0xd1b5_4a32_d192_ed03);
        let mut uniform_hit = false;
        for _ in 0..CAP {
            let e = energy(draw(&mut t, 11), draw(&mut t, 11), draw(&mut t, 4), draw(&mut t, 8));
            uniform_evals += 1;
            if e == 0 { uniform_hit = true; break; }
        }
        uniform_hits += u64::from(uniform_hit);
    }
    println!("metropolis seeds={SEEDS} cap={CAP} hits={anneal_hits} energy_evals={anneal_evals}");
    println!("uniform_valid seeds={SEEDS} cap={CAP} hits={uniform_hits} energy_evals={uniform_evals}");
    println!("gaussian_normalized inversions=1 point_checked=true");
    println!("RUN_OK=1");
}
