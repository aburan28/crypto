//! Doubling-orbit factor base: exact rows and coordinate-only toy descent.
use std::collections::{HashMap, HashSet};
#[derive(Clone, Copy, Debug, Hash, PartialEq, Eq)]
struct Pt {
    x: u64,
    y: u64,
    o: bool,
}
const O: Pt = Pt {
    x: 0,
    y: 0,
    o: true,
};
fn mm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn pw(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 == 1 {
            z = mm(z, a, p)
        }
        a = mm(a, a, p);
        e >>= 1;
    }
    z
}
fn neg(q: Pt, p: u64) -> Pt {
    if q.o {
        q
    } else {
        Pt {
            y: if q.y == 0 { 0 } else { p - q.y },
            ..q
        }
    }
}
fn add(u: Pt, v: Pt, p: u64, adds: &mut u64) -> Pt {
    *adds += 1;
    if u.o {
        return v;
    }
    if v.o {
        return u;
    }
    if u.x == v.x && (u.y + v.y) % p == 0 {
        return O;
    }
    let (num, den) = if u.x == v.x {
        ((3 * mm(u.x, u.x, p) + p - 3) % p, (2 * u.y) % p)
    } else {
        ((v.y + p - u.y) % p, (v.x + p - u.x) % p)
    };
    let lam = mm(num, pw(den, p - 2, p), p);
    let x = (mm(lam, lam, p) + 2 * p - u.x - v.x) % p;
    Pt {
        x,
        y: (mm(lam, (u.x + p - x) % p, p) + p - u.y) % p,
        o: false,
    }
}
fn lift(x: u64, p: u64) -> Option<Pt> {
    let rhs = (mm(mm(x, x, p), x, p) + p - mm(3, x, p) + 40) % p;
    if rhs == 0 {
        return Some(Pt { x, y: 0, o: false });
    }
    let y = pw(rhs, (p + 1) / 4, p);
    (mm(y, y, p) == rhs).then_some(Pt {
        x,
        y: y.min(p - y),
        o: false,
    })
}
fn rnd(state: &mut u64) -> u64 {
    let mut z = (*state).wrapping_add(0x9e3779b97f4a7c15);
    *state = z;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}
fn random_base(p: u64, b: usize, seed: u64) -> Vec<Pt> {
    let mut st = seed;
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    while out.len() < b {
        let x = 1 + rnd(&mut st) % (p - 1);
        if seen.insert(x) {
            if let Some(q) = lift(x, p) {
                if q.y != 0 {
                    out.push(q)
                }
            }
        }
    }
    out
}
fn mul(mut k: u64, mut q: Pt, p: u64, ops: &mut u64) -> Pt {
    let mut out = O;
    while k > 0 {
        if k & 1 == 1 {
            out = add(out, q, p, ops)
        }
        k >>= 1;
        if k > 0 {
            q = add(q, q, p, ops)
        }
    }
    out
}
fn orbit(seed: Pt, b: usize, p: u64, ops: &mut u64) -> Vec<Pt> {
    let mut v = vec![seed];
    while v.len() < b {
        v.push(add(*v.last().unwrap(), *v.last().unwrap(), p, ops))
    }
    v
}
#[derive(Clone, Copy)]
struct Witness {
    ids: [u8; 8],
    mask: u16,
    m: u8,
}
struct Inventory {
    tuples: u64,
    support: usize,
    xdegree: usize,
    ops: u64,
    buckets: Vec<Vec<(Pt, Witness)>>,
}
fn combos<F: FnMut(&[usize])>(
    n: usize,
    m: usize,
    start: usize,
    chosen: &mut Vec<usize>,
    f: &mut F,
) {
    if chosen.len() == m {
        f(chosen);
        return;
    }
    let need = m - chosen.len();
    for i in start..=n - need {
        chosen.push(i);
        combos(n, m, i + 1, chosen, f);
        chosen.pop();
    }
}
fn inventory(base: &[Pt], p: u64, m: usize) -> Inventory {
    let mut table = HashMap::new();
    let mut xset = HashSet::new();
    let mut tuples = 0;
    let mut ops = 0;
    combos(base.len(), m, 0, &mut Vec::new(), &mut |ids| {
        for mask in 0..(1_u16 << m) {
            let mut s = O;
            for (j, &i) in ids.iter().enumerate() {
                let pt = if mask & (1 << j) == 0 {
                    base[i]
                } else {
                    neg(base[i], p)
                };
                s = add(s, pt, p, &mut ops);
            }
            tuples += 1;
            if !s.o {
                xset.insert(s.x);
            }
            table.entry(s).or_insert_with(|| {
                let mut a = [0_u8; 8];
                for (j, &i) in ids.iter().enumerate() {
                    a[j] = i as u8
                }
                Witness {
                    ids: a,
                    mask,
                    m: m as u8,
                }
            });
        }
    });
    let support = table.len();
    let mut buckets = vec![Vec::new(); 257];
    for (point, witness) in table {
        let tag = if point.o {
            256
        } else {
            (point.x & 255) as usize
        };
        buckets[tag].push((point, witness));
    }
    Inventory {
        tuples,
        support,
        xdegree: xset.len(),
        ops,
        buckets,
    }
}
fn witness_sum(base: &[Pt], w: Witness, p: u64, ops: &mut u64) -> Pt {
    let mut s = O;
    for j in 0..w.m as usize {
        let q = base[w.ids[j] as usize];
        s = add(
            s,
            if w.mask & (1 << j) == 0 { q } else { neg(q, p) },
            p,
            ops,
        );
    }
    s
}
fn lookup(q: Pt, base: &[Pt], inv: &Inventory, p: u64) -> (Option<Witness>, usize, usize, u64) {
    let tag = if q.o { 256 } else { q.x & 255 };
    let mut candidates = 0;
    let mut false_hits = 0;
    let mut verification_ops = 0;
    let mut found = None;
    for &(s, w) in &inv.buckets[tag as usize] {
        candidates += 1;
        if s == q {
            assert_eq!(witness_sum(base, w, p, &mut verification_ops), q);
            found = Some(w)
        } else {
            false_hits += 1;
        }
    }
    (found, candidates, false_hits, verification_ops)
}
fn orbit_coefficient(w: Witness, r: u64) -> u64 {
    let mut c = 0_i64;
    for j in 0..w.m as usize {
        let v = (1_u64 << w.ids[j]) % r;
        c += if w.mask & (1 << j) == 0 {
            v as i64
        } else {
            -(v as i64)
        };
    }
    c.rem_euclid(r as i64) as u64
}
fn point_count(p: u64) -> u64 {
    let mut n = 1;
    for x in 0..p {
        let v = (mm(mm(x, x, p), x, p) + p - mm(3, x, p) + 40) % p;
        n += if v == 0 {
            1
        } else if pw(v, (p - 1) / 2, p) == 1 {
            2
        } else {
            0
        };
    }
    n
}
#[derive(Clone, Copy)]
struct State {
    pt: Pt,
    a: u64,
    b: u64,
}
fn rho(g: Pt, q: Pt, p: u64, r: u64) -> (u64, u64, u64) {
    fn step(s: State, g: Pt, q: Pt, p: u64, r: u64, ops: &mut u64) -> State {
        match if s.pt.o { 0 } else { s.pt.x % 3 } {
            0 => State {
                pt: add(s.pt, g, p, ops),
                a: (s.a + 1) % r,
                b: s.b,
            },
            1 => State {
                pt: add(s.pt, q, p, ops),
                a: s.a,
                b: (s.b + 1) % r,
            },
            _ => State {
                pt: add(s.pt, s.pt, p, ops),
                a: 2 * s.a % r,
                b: 2 * s.b % r,
            },
        }
    }
    let mut ops = 0;
    for restart in 0..16 {
        let a0 = 1 + restart;
        let b0 = 2 + restart;
        let seed = add(
            mul(a0, g, p, &mut ops),
            mul(b0, q, p, &mut ops),
            p,
            &mut ops,
        );
        let mut t = State {
            pt: seed,
            a: a0,
            b: b0,
        };
        let mut h = t;
        for iter in 1..=2 * r {
            t = step(t, g, q, p, r, &mut ops);
            h = step(step(h, g, q, p, r, &mut ops), g, q, p, r, &mut ops);
            if t.pt == h.pt {
                let den = (h.b + r - t.b) % r;
                if den != 0 {
                    let guess = mm((t.a + r - h.a) % r, pw(den, r - 2, r), r);
                    assert_eq!(mul(guess, g, p, &mut 0), q);
                    return (ops, iter, restart);
                }
                break;
            }
        }
    }
    panic!("rho exhausted restarts")
}
fn run_toy() {
    let p = 131071;
    let h = 37;
    let r = 3541;
    let n = h * r;
    assert_eq!(point_count(p), n);
    assert!((2_u64..).take_while(|d| *d * *d <= r).all(|d| r % d != 0));
    let seed = lift(0, p).unwrap();
    let mut ops = 0;
    assert_eq!(mul(n, seed, p, &mut ops), O);
    assert_ne!(mul(h, seed, p, &mut ops), O);
    assert_ne!(mul(r, seed, p, &mut ops), O);
    let g = mul(h, lift(3, p).unwrap(), p, &mut ops);
    assert_ne!(g, O);
    assert_eq!(mul(r, g, p, &mut ops), O);
    println!("toy_p={p} N={n} r={r} h={h} raw_seed={seed:?} external_G={g:?}");
    for k in [1, 17, 257, 2026, 3540] {
        let q = mul(k, g, p, &mut 0);
        println!(
            "rho_d={k} group_ops_iterations_restart={:?}",
            rho(g, q, p, r)
        );
    }
    for b in [8, 10, 12] {
        let mut build = 0;
        let raw = orbit(seed, b, p, &mut build);
        let mut proj_ops = 0;
        let proj = raw
            .iter()
            .map(|&q| mul(h, q, p, &mut proj_ops))
            .collect::<Vec<_>>();
        assert!(proj.iter().all(|&q| !q.o && mul(r, q, p, &mut 0) == O));
        let mut rnd_ops = 0;
        let mut random = Vec::new();
        let mut seen = HashSet::new();
        for q in random_base(p, b * 2, 20261129 + b as u64) {
            let z = mul(h, q, p, &mut rnd_ops);
            if !z.o && seen.insert(z.x) {
                random.push(z)
            }
            if random.len() == b {
                break;
            }
        }
        assert_eq!(random.len(), b);
        assert!(random.iter().all(|&q| !q.o && mul(r, q, p, &mut 0) == O));
        assert_eq!(raw.iter().map(|q| q.x).collect::<HashSet<_>>().len(), b);
        assert_eq!(proj.iter().map(|q| q.x).collect::<HashSet<_>>().len(), b);
        let mut free = 0;
        let mut random_free = 0;
        let mut fake_rejected = 0;
        for i in 0..b - 1 {
            free += usize::from(
                add(
                    add(proj[i], proj[i], p, &mut 0),
                    neg(proj[i + 1], p),
                    p,
                    &mut 0,
                ) == O,
            );
            random_free += usize::from(
                add(
                    add(random[i], random[i], p, &mut 0),
                    neg(random[i + 1], p),
                    p,
                    &mut 0,
                ) == O,
            );
            fake_rejected +=
                usize::from(add(add(proj[i], proj[i], p, &mut 0), proj[i + 1], p, &mut 0) != O);
        }
        assert_eq!(free, b - 1);
        assert_eq!(random_free, 0);
        assert_eq!(fake_rejected, b - 1);
        println!("B={b} orbit_build_doubles={build} projection_ops={proj_ops} random_projection_ops={rnd_ops} free_rows={free} random_same_rows={random_free} sign_flipped_rows_rejected={fake_rejected}");
        for (label, base) in [
            ("orbit_raw", &raw),
            ("orbit_projected", &proj),
            ("random_projected", &random),
        ] {
            for m in 3..=8 {
                let inv = inventory(base, p, m);
                if m == 6 {
                    let mut controls = Vec::new();
                    let mut recovered = Vec::new();
                    let g_witness = lookup(g, base, &inv, p).0;
                    for k in [1, 17, 257, 2026, 3540] {
                        let q = mul(k, g, p, &mut 0);
                        let (w, candidates, false_hits, verify_ops) = lookup(q, base, &inv, p);
                        controls.push((w.is_some(), candidates, false_hits, verify_ops));
                        if label == "orbit_projected" {
                            if let (Some(gw), Some(qw)) = (g_witness, w) {
                                let cg = orbit_coefficient(gw, r);
                                let cq = orbit_coefficient(qw, r);
                                assert_ne!(cg, 0);
                                let guess = mm(cq, pw(cg, r - 2, r), r);
                                assert_eq!(mul(guess, g, p, &mut 0), q);
                                assert_eq!(guess, k);
                                recovered.push((k, guess));
                            }
                        }
                    }
                    println!("  {label} m={m} tuples={} support={} xdegree={} group_ops={} locator_panel={controls:?} recovered={recovered:?}",inv.tuples,inv.support,inv.xdegree,inv.ops);
                } else {
                    println!(
                        "  {label} m={m} tuples={} support={} xdegree={} group_ops={}",
                        inv.tuples, inv.support, inv.xdegree, inv.ops
                    );
                }
            }
        }
    }
}
fn run_m61() {
    let p = (1_u64 << 61) - 1;
    let r = 329406144237565159;
    let h = 7;
    let raw = Pt {
        x: 0,
        y: 313662643971843112,
        o: false,
    };
    let mut ops = 0;
    let seed = mul(h, raw, p, &mut ops);
    assert!(!seed.o && mul(r, seed, p, &mut 0) == O);
    let b = 2447;
    let mut builds = 0;
    let v = orbit(seed, b, p, &mut builds);
    let labels = v.iter().map(|q| q.x).collect::<HashSet<_>>();
    assert_eq!(labels.len(), b);
    for i in 0..b - 1 {
        assert_eq!(add(v[i], v[i], p, &mut 0), v[i + 1]);
    }
    println!("M61_B={b} seed={seed:?} projected_seed_ops={ops} orbit_build_doubles={builds} unique_x={} verified_free_rows={} six_tuple_count={}",labels.len(),b-1,64_u128*(b as u128)*(b as u128-1)*(b as u128-2)*(b as u128-3)*(b as u128-4)*(b as u128-5)/720);
}
fn main() {
    run_toy();
    run_m61();
}
