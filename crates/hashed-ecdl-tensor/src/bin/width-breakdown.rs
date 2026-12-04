//! Per-gadget width breakdown of the relation encoder's primitives.
//!
//! Each row isolates one primitive (a squaring, a product, a constant product,
//! a free-quotient reduction, a modular product, an addition, a curve check)
//! and measures its primal-graph treewidth bounds, so that the ~2b width of the
//! full relation networks can be attributed to gadgets. Two further rows build
//! the Semaev S3 relation and the x-only differential identity in
//! *integer-expanded* form: every term is formed over the integers, unsigned,
//! and the single modular condition is `LHS + k^- p = RHS + k^+ p` with free
//! quotients, so no intermediate word is reduced to field width. This tests
//! whether deferring the reduction keeps the operand buses narrow. One JSON row
//! per network.

use hashed_ecdl_tensor::encoding::{Encoder, Multiplier};
use hashed_ecdl_tensor::treewidth::{analyse, eliminate_best_of, mmd_plus_lower_bound, reduce, Heuristic, PrimalGraph};
use hashed_ecdl_tensor::network::Word;
use hashed_ecdl_tensor::{BigUint, Limits, Meter, Result};
use num_traits::Zero;
use serde_json::json;
use std::time::Instant;

fn meter() -> Meter {
    Meter::new(Limits {
        steps: u64::MAX / 4,
        vector: 1 << 34,
        bits: 1 << 30,
    })
}

fn is_prime(n: &BigUint) -> bool {
    if *n < BigUint::from(2u32) {
        return false;
    }
    let mut d = BigUint::from(2u32);
    while &d * &d <= *n {
        if (n % &d).is_zero() {
            return false;
        }
        d += BigUint::from(1u32);
    }
    true
}

/// A random-looking b-bit prime (the first prime above 2^(b-1)).
fn prime(bits: usize) -> BigUint {
    let mut n = BigUint::from(2u32).pow(bits as u32 - 1) + BigUint::from(1u32);
    while !is_prime(&n) {
        n += BigUint::from(2u32);
    }
    n
}

struct Ctx {
    b: usize,
    h: usize,
    p: BigUint,
    a: BigUint,
    bb: BigUint,
    x3: BigUint,
}

/// Exact treewidth by branch and bound: Bodlaender-Koster safe reductions,
/// clique and MMD+ lower bounds, min-fill-lazy upper bounds, branching on
/// lowest-degree vertices. Returns (lower, upper, exact).
fn exact_treewidth(graph: &PrimalGraph, node_budget: u64) -> (usize, usize, bool) {
    struct Search {
        best: usize,
        nodes: u64,
        budget: u64,
    }
    fn eliminate(g: &PrimalGraph, v: u32) -> PrimalGraph {
        let mut next = PrimalGraph {
            adjacency: g.adjacency.clone(),
            arities: g.arities.clone(),
        };
        let neighbours: Vec<u32> = next.adjacency[v as usize].iter().copied().collect();
        for (i, &u) in neighbours.iter().enumerate() {
            for &w in &neighbours[i + 1..] {
                next.adjacency[u as usize].insert(w);
                next.adjacency[w as usize].insert(u);
            }
        }
        for &u in &neighbours {
            next.adjacency[u as usize].remove(&v);
        }
        next.adjacency[v as usize].clear();
        next
    }
    fn search(g: &PrimalGraph, width_so_far: usize, state: &mut Search) -> usize {
        if state.nodes >= state.budget {
            return usize::MAX;
        }
        state.nodes += 1;
        let clique = g.clique_lower_bound();
        let mmd = mmd_plus_lower_bound(g);
        let lower = clique.max(mmd);
        let reduction = reduce(g, lower);
        let mut lb = lower.max(reduction.low);
        let core = &reduction.core;
        lb = lb.max(core.clique_lower_bound()).max(mmd_plus_lower_bound(core));
        let width = width_so_far.max(reduction.width);
        if lb.max(width) >= state.best {
            return usize::MAX;
        }
        if core.variable_count() == 0 {
            state.best = state.best.min(width.max(lb));
            return state.best;
        }
        let heur = eliminate_best_of(core, Heuristic::MinFillLazy, 1).width;
        let ub = width.max(heur).max(lb);
        if ub < state.best {
            state.best = ub;
        }
        if lb >= state.best {
            return usize::MAX;
        }
        let mut verts: Vec<u32> = (0..core.variable_count() as u32).collect();
        verts.sort_by_key(|&v| core.adjacency[v as usize].len());
        for &v in &verts {
            let fill = core.adjacency[v as usize].len();
            if width.max(fill) >= state.best {
                continue;
            }
            let next = eliminate(core, v);
            let sub = search(&next, width.max(fill), state);
            if sub == usize::MAX && state.nodes >= state.budget {
                return usize::MAX;
            }
        }
        usize::MAX
    }
    let initial = eliminate_best_of(graph, Heuristic::MinFillLazy, 8).width;
    let mut state = Search {
        best: initial,
        nodes: 0,
        budget: node_budget,
    };
    search(graph, 0, &mut state);
    let exact = state.nodes < state.budget;
    let lower = graph
        .clique_lower_bound()
        .max(mmd_plus_lower_bound(graph));
    (lower, state.best, exact)
}

/// Vertex separation of a fixed order (an upper bound on the pathwidth).
fn separation(graph: &PrimalGraph, order: &[u32]) -> usize {
    let n = graph.variable_count();
    let mut placed = vec![false; n];
    let mut cnt = vec![0usize; n];
    let mut boundary = 0usize;
    let mut best = 0usize;
    for &v in order {
        placed[v as usize] = true;
        if cnt[v as usize] > 0 {
            boundary -= 1;
        }
        for &u in &graph.adjacency[v as usize] {
            if !placed[u as usize] {
                if cnt[u as usize] == 0 {
                    boundary += 1;
                }
                cnt[u as usize] += 1;
            }
        }
        best = best.max(boundary);
    }
    best
}

/// Best vertex separation over BFS, DFS, random and elimination orders: an
/// upper bound on the pathwidth, to compare branching (treewidth) against
/// linear orders.
fn pathwidth_bound(graph: &PrimalGraph, restarts: usize, extra: &[Vec<u32>]) -> usize {
    let n = graph.variable_count();
    if n == 0 {
        return 0;
    }
    let mut best = usize::MAX;
    for order in extra {
        if order.len() == n {
            best = best.min(separation(graph, order));
        }
    }
    for root in 0..n.min(24) {
        let mut visited = vec![false; n];
        let mut order = Vec::with_capacity(n);
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(root as u32);
        visited[root] = true;
        while let Some(v) = queue.pop_front() {
            order.push(v);
            let mut nb: Vec<u32> = graph.adjacency[v as usize].iter().copied().collect();
            nb.sort_unstable();
            for u in nb {
                if !visited[u as usize] {
                    visited[u as usize] = true;
                    queue.push_back(u);
                }
            }
        }
        best = best.min(separation(graph, &order));
    }
    // Edge creation order (the encoder creates column-organized gadgets
    // column by column) and its reverse.
    let identity: Vec<u32> = (0..n as u32).collect();
    best = best.min(separation(graph, &identity));
    let mut reversed = identity.clone();
    reversed.reverse();
    best = best.min(separation(graph, &reversed));
    let mut rng = 0x9e3779b97f4a7c15u64;
    for _ in 0..restarts {
        let mut order: Vec<u32> = (0..n as u32).collect();
        for i in (1..n).rev() {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            let j = (rng as usize) % (i + 1);
            order.swap(i, j);
        }
        best = best.min(separation(graph, &order));
    }
    best
}

fn ctx(bits: usize) -> Ctx {
    let p = prime(bits);
    // Curve constants and the fixed abscissa, all below p and of full width.
    let a = (&p * BigUint::from(3u32) / BigUint::from(7u32)) % &p;
    let bb = (&p * BigUint::from(5u32) / BigUint::from(11u32)) % &p;
    let x3 = (&p * BigUint::from(13u32) / BigUint::from(17u32)) % &p;
    Ctx {
        b: bits,
        h: bits / 2,
        p,
        a,
        bb,
        x3,
    }
}

type Build = fn(&mut Encoder, &Ctx, Multiplier, &Meter) -> Result<()>;

fn free(e: &mut Encoder, width: usize, padded: usize, m: &Meter) -> Result<Word> {
    Ok(Encoder::pad(&e.input_word(width, m)?, padded)?)
}

fn konst(w: usize, v: &BigUint) -> Result<Word> {
    Encoder::constant(w.max(v.bits() as usize), v)
}

/// Unsigned integer product; operands are zero-padded to a common width.
fn mul(
    e: &mut Encoder,
    mult: Multiplier,
    m: &Meter,
    x: &Word,
    y: &Word,
    w: usize,
) -> Result<Word> {
    let w = w.max(x.width()).max(y.width());
    let x = Encoder::pad(x, w)?;
    let y = Encoder::pad(y, w)?;
    match mult {
        Multiplier::Karatsuba => e.karatsuba_multiply(&x, &y, m),
        Multiplier::CarrySave => e.carry_save_multiply(&x, &y, m),
        Multiplier::Booth => e.booth_multiply(&x, &y, m),
        Multiplier::Fourier => e.integer_multiply(&x, &y, m),
        _ => e.schoolbook_multiply(&x, &y, m),
    }
}

/// Unsigned ripple addition; operands are zero-padded to a common width.
fn add(e: &mut Encoder, m: &Meter, x: &Word, y: &Word, w: usize) -> Result<Word> {
    let w = w.max(x.width()).max(y.width());
    let x = Encoder::pad(x, w)?;
    let y = Encoder::pad(y, w)?;
    e.integer_add(&x, &y, m)
}

fn eq(e: &mut Encoder, m: &Meter, x: &Word, y: &Word) -> Result<()> {
    let w = x.width().max(y.width());
    let x = Encoder::pad(x, w)?;
    let y = Encoder::pad(y, w)?;
    e.assert_equal(&x, &y, m)
}

fn word_one() -> Result<Word> {
    Encoder::constant(1, &BigUint::from(1u32))
}

fn gadgets() -> Vec<(&'static str, Build)> {
    vec![
        ("int-square-small", |e, c, mult, m| {
            let x = free(e, c.h, c.b, m)?;
            mul(e, mult, m, &x, &x, c.b)?;
            Ok(())
        }),
        ("int-square-full", |e, c, mult, m| {
            let x = free(e, c.b, c.b, m)?;
            mul(e, mult, m, &x, &x, c.b)?;
            Ok(())
        }),
        ("int-mul-small-small", |e, c, mult, m| {
            let x = free(e, c.h, c.b, m)?;
            let y = free(e, c.h, c.b, m)?;
            mul(e, mult, m, &x, &y, c.b)?;
            Ok(())
        }),
        ("int-mul-full-full", |e, c, mult, m| {
            let x = free(e, c.b, c.b, m)?;
            let y = free(e, c.b, c.b, m)?;
            mul(e, mult, m, &x, &y, c.b)?;
            Ok(())
        }),
        ("int-mul-const-full", |e, c, mult, m| {
            let t = free(e, c.b, c.b, m)?;
            let q = konst(c.b, &c.p)?;
            mul(e, mult, m, &t, &q, c.b)?;
            Ok(())
        }),
        ("int-mul-const-wide", |e, c, mult, m| {
            let k = free(e, 2 * c.b, 2 * c.b, m)?;
            let q = konst(2 * c.b, &c.p)?;
            mul(e, mult, m, &k, &q, 2 * c.b)?;
            Ok(())
        }),
        (
            "reduce-wide-free-quotient",
            |e, c, mult, m| {
                let z = free(e, 2 * c.b, 2 * c.b, m)?;
                let theta = free(e, c.b, c.b, m)?;
                let r = free(e, c.b, c.b, m)?;
                let q = konst(c.b, &c.p)?;
                let t = mul(e, mult, m, &theta, &q, c.b)?;
                let sum = add(e, m, &t, &r, 2 * c.b)?;
                eq(e, m, &z, &sum)?;
                let lt = e.less_than(&r, &q, m)?;
                eq(e, m, &lt, &word_one()?)
            },
        ),
        ("mod-mul-small-small", |e, c, _mult, m| {
            let x = free(e, c.h, c.b, m)?;
            let y = free(e, c.h, c.b, m)?;
            e.modular_multiply(&x, &y, &c.p, m)?;
            Ok(())
        }),
        ("mod-mul-full-full", |e, c, _mult, m| {
            let x = free(e, c.b, c.b, m)?;
            let y = free(e, c.b, c.b, m)?;
            e.modular_multiply(&x, &y, &c.p, m)?;
            Ok(())
        }),
        ("mod-square-full", |e, c, _mult, m| {
            let x = free(e, c.b, c.b, m)?;
            e.modular_multiply(&x, &x, &c.p, m)?;
            Ok(())
        }),
        ("mod-square-small", |e, c, _mult, m| {
            let x = free(e, c.h, c.b, m)?;
            e.modular_multiply(&x, &x, &c.p, m)?;
            Ok(())
        }),
        ("mod-add-full-full", |e, c, _mult, m| {
            let x = free(e, c.b, c.b, m)?;
            let y = free(e, c.b, c.b, m)?;
            e.modular_add(&x, &y, &c.p, m)?;
            Ok(())
        }),
        ("int-add-full-full", |e, c, _mult, m| {
            let x = free(e, c.b, c.b, m)?;
            let y = free(e, c.b, c.b, m)?;
            e.integer_add(&x, &y, m)?;
            Ok(())
        }),
        ("curve-check", |e, c, _mult, m| {
            let x = free(e, c.b, c.b, m)?;
            let y = free(e, c.b, c.b, m)?;
            let a = konst(c.b, &c.a)?;
            let bb = konst(c.b, &c.bb)?;
            let x2 = e.modular_multiply(&x, &x, &c.p, m)?;
            let x3 = e.modular_multiply(&x2, &x, &c.p, m)?;
            let ax = e.modular_multiply(&a, &x, &c.p, m)?;
            let rhs = e.modular_add(&x3, &ax, &c.p, m)?;
            let rhs = e.modular_add(&rhs, &bb, &c.p, m)?;
            let y2 = e.modular_multiply(&y, &y, &c.p, m)?;
            eq(e, m, &y2, &rhs)
        }),
        ("s3-small-integer", s3_integer),
        ("xonly-small-integer", xonly_integer),
        ("rel-xonly", |e, c, mult, m| xonly_rel(e, c, mult, m, RelPart::All)),
        ("rel-xonly-no-xrd", |e, c, mult, m| xonly_rel(e, c, mult, m, RelPart::NoXrd)),
        ("rel-xonly-no-sq", |e, c, mult, m| xonly_rel(e, c, mult, m, RelPart::NoSq)),
        ("rel-xonly-no-d2", |e, c, mult, m| xonly_rel(e, c, mult, m, RelPart::NoD2)),
        ("rel-s3", |e, c, mult, m| s3_rel(e, c, mult, m)),
        ("rel-s4-e3formula-invalid", |e, c, mult, m| s4_e3_formula(e, c, mult, m)),
        ("rel-collinear-partial", |e, c, mult, m| rel_collinear(e, c, mult, m, false)),
        ("rel-collinear-partial-curve", |e, c, mult, m| rel_collinear(e, c, mult, m, true)),
        ("rel-s3-split", |e, c, mult, m| s3_split(e, c, mult, m)),
    ]
}

/// S3 with the b-bit product bus kept in split form: `p = pL + 2^h pH` with
/// free b/2-bit halves, so every variable-variable product is between b/2-bit
/// buses (x1·x2, pH², pL², pH·pL, d², s·pH, s·pL) instead of a b-bit
/// squaring and a (b/2)×b product.
fn s3_split(e: &mut Encoder, c: &Ctx, mult: Multiplier, m: &Meter) -> Result<()> {
    let (b, h) = (c.b, c.h);
    let x1 = free(e, h, b, m)?;
    let x2 = free(e, h, b, m)?;
    e.set_multiplier(mult);
    let p = c.p.clone();
    let a = konst(b, &c.a)?;
    let xr2 = konst(b, &(&c.x3 * &c.x3 % &p))?;
    let four_b = konst(b, &((BigUint::from(4u32) * &c.bb) % &p))?;
    let two_bb = konst(b, &((BigUint::from(2u32) * &c.bb) % &p))?;
    let shift = konst(b, &(BigUint::from(1u32) << h))?;
    let shift2 = konst(b, &((BigUint::from(1u32) << (2 * h)) % &p))?;
    let p12 = e.modular_multiply(&x1, &x2, &p, m)?;
    // split bus: p12 = pL + 2^h pH
    let ph = free(e, h, b, m)?;
    let pl = free(e, h, b, m)?;
    let ph_sh = e.modular_multiply(&ph, &shift, &p, m)?;
    let split_sum = e.modular_add(&ph_sh, &pl, &p, m)?;
    eq(e, m, &split_sum, &p12)?;
    let s = e.modular_add(&x1, &x2, &p, m)?;
    let d = e.modular_subtract(&x2, &x1, &p, m)?;
    let d2 = e.modular_multiply(&d, &d, &p, m)?;
    let term1 = e.modular_multiply(&d2, &xr2, &p, m)?;
    // p^2 = pH^2 2^b + 2 pH pL 2^h + pL^2
    let ph2 = e.modular_multiply(&ph, &ph, &p, m)?;
    let pl2 = e.modular_multiply(&pl, &pl, &p, m)?;
    let phpl = e.modular_multiply(&ph, &pl, &p, m)?;
    let phpl2 = e.modular_add(&phpl, &phpl, &p, m)?;
    let ph2_sh = e.modular_multiply(&ph2, &shift2, &p, m)?;
    let phpl_sh = e.modular_multiply(&phpl2, &shift, &p, m)?;
    let psq = e.modular_add(&ph2_sh, &phpl_sh, &p, m)?;
    let psq = e.modular_add(&psq, &pl2, &p, m)?;
    // (p - a)^2 = p^2 - 2ap + a^2
    let two_a = konst(b, &(BigUint::from(2u32) * &c.a % &p))?;
    let two_ap = e.modular_multiply(&two_a, &p12, &p, m)?;
    let a2 = konst(b, &(&c.a * &c.a % &p))?;
    let term3 = e.modular_subtract(&psq, &two_ap, &p, m)?;
    let term3 = e.modular_add(&term3, &a2, &p, m)?;
    // s(p + a) = s pH 2^h + s pL + s a
    let sp_h = e.modular_multiply(&s, &ph, &p, m)?;
    let sp_l = e.modular_multiply(&s, &pl, &p, m)?;
    let sa = e.modular_multiply(&s, &a, &p, m)?;
    let sp_h_sh = e.modular_multiply(&sp_h, &shift, &p, m)?;
    let sp = e.modular_add(&sp_h_sh, &sp_l, &p, m)?;
    let sp = e.modular_add(&sp, &sa, &p, m)?;
    let inner = e.modular_add(&sp, &two_bb, &p, m)?;
    let two_xr = konst(b, &(BigUint::from(2u32) * &c.x3 % &p))?;
    let term2 = e.modular_multiply(&inner, &two_xr, &p, m)?;
    let term4 = e.modular_multiply(&s, &four_b, &p, m)?;
    let left = e.modular_add(&term1, &term3, &p, m)?;
    let right = e.modular_add(&term2, &term4, &p, m)?;
    eq(e, m, &left, &right)
}

#[derive(Clone, Copy)]
enum RelPart { All, NoXrd, NoSq, NoD2 }

/// The x-only differential relation as in `relations::xonly_small_x`, with
/// individual variable-variable products optionally replaced by a free bus.
/// The variants are diagnostics, not sound relations: they measure how much
/// each gadget contributes to the width.
fn xonly_rel(e: &mut Encoder, c: &Ctx, mult: Multiplier, m: &Meter, part: RelPart) -> Result<()> {
    let (b, h) = (c.b, c.h);
    let x1 = free(e, h, b, m)?;
    let x2 = free(e, h, b, m)?;
    let xd = free(e, b, b, m)?;
    e.set_multiplier(mult);
    let p = c.p.clone();
    let t1 = e.modular_multiply(&x1, &x2, &p, m)?;
    let a = konst(b, &c.a)?;
    let t2 = e.modular_subtract(&t1, &a, &p, m)?;
    let t3 = match part {
        RelPart::NoSq => free(e, b, b, m)?,
        _ => e.modular_multiply(&t2, &t2, &p, m)?,
    };
    let s = e.modular_add(&x1, &x2, &p, m)?;
    let four_b = konst(b, &((BigUint::from(4u32) * &c.bb) % &p))?;
    let t4 = e.modular_multiply(&four_b, &s, &p, m)?;
    let rhs = e.modular_subtract(&t3, &t4, &p, m)?;
    let dx = e.modular_subtract(&x2, &x1, &p, m)?;
    let d2 = match part {
        RelPart::NoD2 => free(e, b, b, m)?,
        _ => e.modular_multiply(&dx, &dx, &p, m)?,
    };
    let xr = konst(b, &c.x3)?;
    let lhs = match part {
        RelPart::NoXrd => free(e, b, b, m)?,
        _ => e.modular_multiply(&xr, &xd, &p, m)?,
    };
    let lhs = e.modular_multiply(&lhs, &d2, &p, m)?;
    eq(e, m, &lhs, &rhs)
}

/// **Not the Semaev S4.**  This is the closed form
/// `(e3 + a e1)^2 - 4 (e4 + b)(e2 + a) = 0`, which is *not* the fourth
/// summation polynomial.  On the M31 witness
/// P=(0,1838103288), Q=(1,749117756), U=(2,2095824861),
/// V=(431228545,44974443) with P+Q+U+V=O, the residual is 942871435 != 0
/// (see `semantic_control.py`).  The correct compact S4 is the chained S3
/// construction (`chained-s4-smallx`), which vanishes on the witness.
/// Kept only as a historical gadget label; do not interpret its width as an
/// S4 encoding.
fn s4_e3_formula(e: &mut Encoder, c: &Ctx, mult: Multiplier, m: &Meter) -> Result<()> {
    let (b, h) = (c.b, c.h);
    let x1 = free(e, h, b, m)?;
    let x2 = free(e, h, b, m)?;
    let x3 = free(e, h, b, m)?;
    let x4 = konst(b, &c.x3)?;
    e.set_multiplier(mult);
    let p = c.p.clone();
    let a = konst(b, &c.a)?;
    let bb = konst(b, &c.bb)?;
    let x12 = e.modular_multiply(&x1, &x2, &p, m)?;
    let x13 = e.modular_multiply(&x1, &x3, &p, m)?;
    let x23 = e.modular_multiply(&x2, &x3, &p, m)?;
    let x123 = e.modular_multiply(&x12, &x3, &p, m)?;
    let s01 = e.modular_add(&x12, &x13, &p, m)?;
    let s = e.modular_add(&s01, &x23, &p, m)?;
    let s_x4 = e.modular_multiply(&s, &x4, &p, m)?;
    let e3 = e.modular_add(&x123, &s_x4, &p, m)?;
    let s12 = e.modular_add(&x1, &x2, &p, m)?;
    let s123 = e.modular_add(&s12, &x3, &p, m)?;
    let e1 = e.modular_add(&s123, &x4, &p, m)?;
    let a_e1 = e.modular_multiply(&a, &e1, &p, m)?;
    let big_a = e.modular_add(&e3, &a_e1, &p, m)?;
    let e4 = e.modular_multiply(&x123, &x4, &p, m)?;
    let b1 = e.modular_add(&e4, &bb, &p, m)?;
    let x4_s123 = e.modular_multiply(&x4, &s123, &p, m)?;
    let e2 = e.modular_add(&s, &x4_s123, &p, m)?;
    let b2 = e.modular_add(&e2, &a, &p, m)?;
    let lhs = e.modular_multiply(&big_a, &big_a, &p, m)?;
    let four = konst(b, &BigUint::from(4u32))?;
    let prod = e.modular_multiply(&b1, &b2, &p, m)?;
    let rhs = e.modular_multiply(&four, &prod, &p, m)?;
    eq(e, m, &lhs, &rhs)
}

/// **Partial predicate.**  Collinearity of three *distinct* points with
/// `(y2-y1)(x3-x1) = (y3-y1)(x2-x1)`.  This is not the full group-law relation:
/// repeated points need tangent/multiplicity handling.  Counterexample:
/// P1 = P2 = G, P3 = -G gives determinant 0 but P1+P2+P3 = G != O.  The width
/// is a graph measurement of the partial predicate, not a certified S3
/// encoding.  Optionally with the three curve checks.
fn rel_collinear(
    e: &mut Encoder,
    c: &Ctx,
    mult: Multiplier,
    m: &Meter,
    curve_checks: bool,
) -> Result<()> {
    let b = c.b;
    let p = c.p.clone();
    e.set_multiplier(mult);
    let x1 = free(e, b, b, m)?; let y1 = free(e, b, b, m)?;
    let x2 = free(e, b, b, m)?; let y2 = free(e, b, b, m)?;
    let x3 = free(e, b, b, m)?; let y3 = free(e, b, b, m)?;
    if curve_checks {
        let a = konst(b, &c.a)?;
        let bb = konst(b, &c.bb)?;
        for (x, y) in [(&x1, &y1), (&x2, &y2), (&x3, &y3)] {
            let xsq = e.modular_multiply(x, x, &p, m)?;
            let xcb = e.modular_multiply(&xsq, x, &p, m)?;
            let ax = e.modular_multiply(&a, x, &p, m)?;
            let rhs = e.modular_add(&xcb, &ax, &p, m)?;
            let rhs = e.modular_add(&rhs, &bb, &p, m)?;
            let ysq = e.modular_multiply(y, y, &p, m)?;
            eq(e, m, &ysq, &rhs)?;
        }
    }
    let dx31 = e.modular_subtract(&x3, &x1, &p, m)?;
    let dy21 = e.modular_subtract(&y2, &y1, &p, m)?;
    let lhs = e.modular_multiply(&dy21, &dx31, &p, m)?;
    let dx21 = e.modular_subtract(&x2, &x1, &p, m)?;
    let dy31 = e.modular_subtract(&y3, &y1, &p, m)?;
    let rhs2 = e.modular_multiply(&dy31, &dx21, &p, m)?;
    eq(e, m, &lhs, &rhs2)
}

/// Semaev S3 in the harness's modular form (`relations::semaev_s3_small_x`).
fn s3_rel(e: &mut Encoder, c: &Ctx, mult: Multiplier, m: &Meter) -> Result<()> {
    let (b, h) = (c.b, c.h);
    let x1 = free(e, h, b, m)?;
    let x2 = free(e, h, b, m)?;
    let x3 = konst(b, &c.x3)?;
    e.set_multiplier(mult);
    let p = c.p.clone();
    let a = konst(b, &c.a)?;
    let two_b = konst(b, &((&c.bb << 1) % &p))?;
    let four_b = konst(b, &((&c.bb << 2) % &p))?;
    let difference = e.modular_subtract(&x1, &x2, &p, m)?;
    let difference_square = e.modular_multiply(&difference, &difference, &p, m)?;
    let x3_square = e.modular_multiply(&x3, &x3, &p, m)?;
    let term1 = e.modular_multiply(&difference_square, &x3_square, &p, m)?;
    let sum = e.modular_add(&x1, &x2, &p, m)?;
    let product = e.modular_multiply(&x1, &x2, &p, m)?;
    let product_a = e.modular_add(&product, &a, &p, m)?;
    let inner = e.modular_multiply(&sum, &product_a, &p, m)?;
    let inner = e.modular_add(&inner, &two_b, &p, m)?;
    let inner_x3 = e.modular_multiply(&inner, &x3, &p, m)?;
    let term2 = e.modular_add(&inner_x3, &inner_x3, &p, m)?;
    let product_minus_a = e.modular_subtract(&product, &a, &p, m)?;
    let term3 = e.modular_multiply(&product_minus_a, &product_minus_a, &p, m)?;
    let term4 = e.modular_multiply(&sum, &four_b, &p, m)?;
    let left = e.modular_add(&term1, &term3, &p, m)?;
    let right = e.modular_add(&term2, &term4, &p, m)?;
    eq(e, m, &left, &right)
}

/// S3(x1,x2,x3) = (x1-x2)^2 x3^2 - 2((x1+x2)(x1 x2 + a) + 2b) x3 + (x1 x2 - a)^2 - 4b(x1+x2)
/// expanded over the integers with unsigned terms:
///   d2*x3^2 + p12^2 + a^2 + k^- p = 2x3*s*(p12+a) + 4b*s + 4b*x3 + 2a*p12 + k^+ p
/// where s = x1+x2, p12 = x1*x2, d2 = (x2-x1)^2. x1, x2 have h = b/2 free bits.
fn s3_integer(e: &mut Encoder, c: &Ctx, mult: Multiplier, m: &Meter) -> Result<()> {
    let (b, h) = (c.b, c.h);
    let x1 = e.input_word(h, m)?;
    let x2 = e.input_word(h, m)?;
    // d = |x2 - x1| through a free sign bit: x1 + d = x2 + 2*sigma*d.
    let d = e.input_word(h, m)?;
    let sigma = free(e, 1, h, m)?;
    let sd = mul(e, mult, m, &sigma, &d, h)?;
    let sd2 = add(e, m, &sd, &sd, 2 * h)?;
    let right = add(e, m, &x2, &sd2, 2 * h)?;
    let left = add(e, m, &x1, &d, 2 * h)?;
    eq(e, m, &left, &right)?;
    // Products, each as narrow as its operands allow.
    let d2 = mul(e, mult, m, &d, &d, h)?; // < 2^b
    let x3sq = konst(2 * b, &(&c.x3 * &c.x3))?;
    let t1 = mul(e, mult, m, &d2, &x3sq, 2 * b)?; // < 2^{3b}
    let p12 = mul(e, mult, m, &x1, &x2, h)?; // < 2^b
    let sq = mul(e, mult, m, &p12, &p12, b)?; // < 2^{2b}
    let s = add(e, m, &x1, &x2, h)?; // < 2^{h+1}
    let pa = add(e, m, &p12, &konst(b, &c.a)?, b)?; // < 2^{b+1}
    let sp = mul(e, mult, m, &s, &pa, b + 2)?; // < 2^{3h+3}
    let two_x3 = konst(b + 1, &(&c.x3 << 1))?;
    let inner = mul(e, mult, m, &sp, &two_x3, 3 * h + 3)?; // < 2^{5h+4}
    let four_bb = &c.bb << 2;
    let t4 = mul(e, mult, m, &s, &konst(b + 2, &four_bb)?, b + 2)?; // < 2^{3h+4}
    let two_a = &c.a << 1;
    let t6 = mul(e, mult, m, &p12, &konst(b + 1, &two_a)?, b + 1)?; // < 2^{2b+1}
    // Final modular condition with free signed quotient, split into k^+ and k^-.
    // LHS, RHS < 2^(6h+3): t1 = d2*x3^2 < 2^(3b) = 2^(6h) dominates.
    let w = 6 * h + 3;
    let kw = w - b + 1;
    let kp = e.input_word(kw, m)?;
    let km = e.input_word(kw, m)?;
    let q = konst(b, &c.p)?;
    let kpp = mul(e, mult, m, &kp, &q, w)?;
    let kmp = mul(e, mult, m, &km, &q, w)?;
    let a2 = konst(2 * b, &(&c.a * &c.a))?;
    let mut lhs = add(e, m, &t1, &sq, w)?;
    lhs = add(e, m, &lhs, &a2, w)?;
    lhs = add(e, m, &lhs, &kmp, w)?;
    let t5 = konst(2 * b + 2, &(&four_bb * &c.x3))?;
    let mut rhs = add(e, m, &inner, &t4, w)?;
    rhs = add(e, m, &rhs, &t5, w)?;
    rhs = add(e, m, &rhs, &t6, w)?;
    rhs = add(e, m, &rhs, &kpp, w)?;
    eq(e, m, &lhs, &rhs)
}

/// x_R x_D (x2-x1)^2 = (x1 x2 - a)^2 - 4b(x1+x2), expanded over the integers:
///   (x_R x_D) d2 + 2a p12 + 4b s + k^- p = p12^2 + a^2 + k^+ p
/// x1, x2 have h free bits; x_D is a free field element.
fn xonly_integer(e: &mut Encoder, c: &Ctx, mult: Multiplier, m: &Meter) -> Result<()> {
    let (b, h) = (c.b, c.h);
    let x1 = e.input_word(h, m)?;
    let x2 = e.input_word(h, m)?;
    let d = e.input_word(h, m)?;
    let sigma = free(e, 1, h, m)?;
    let sd = mul(e, mult, m, &sigma, &d, h)?;
    let sd2 = add(e, m, &sd, &sd, 2 * h)?;
    let right = add(e, m, &x2, &sd2, 2 * h)?;
    let left = add(e, m, &x1, &d, 2 * h)?;
    eq(e, m, &left, &right)?;
    let d2 = mul(e, mult, m, &d, &d, h)?; // < 2^b
    let xd = free(e, b, b, m)?;
    let xrd = mul(e, mult, m, &konst(b, &c.x3)?, &xd, b)?; // x_R x_D < 2^{2b}
    let lhs1 = mul(e, mult, m, &xrd, &d2, 2 * b)?; // < 2^{3b}
    let p12 = mul(e, mult, m, &x1, &x2, h)?;
    let sq = mul(e, mult, m, &p12, &p12, b)?;
    let s = add(e, m, &x1, &x2, h)?;
    let two_a = &c.a << 1;
    let t6 = mul(e, mult, m, &p12, &konst(b + 1, &two_a)?, b + 1)?;
    let four_bb = &c.bb << 2;
    let t4 = mul(e, mult, m, &s, &konst(b + 2, &four_bb)?, b + 2)?;
    // lhs1 = x_R x_D d2 < 2^(3b); k must absorb |lhs-rhs|/p < 2^(2b+3).
    let w = 3 * b + 3;
    let kw = w - b + 1;
    let kp = e.input_word(kw, m)?;
    let km = e.input_word(kw, m)?;
    let q = konst(b, &c.p)?;
    let kpp = mul(e, mult, m, &kp, &q, w)?;
    let kmp = mul(e, mult, m, &km, &q, w)?;
    let a2 = konst(2 * b, &(&c.a * &c.a))?;
    let mut lhs = add(e, m, &lhs1, &t6, w)?;
    lhs = add(e, m, &lhs, &t4, w)?;
    lhs = add(e, m, &lhs, &kmp, w)?;
    let mut rhs = add(e, m, &sq, &a2, w)?;
    rhs = add(e, m, &rhs, &kpp, w)?;
    eq(e, m, &lhs, &rhs)
}

/// Direct arithmetic check of a multiplier gadget: feed random operands,
/// read the product back from the witness.
fn check_multiplier(bits: usize, mult: Multiplier) -> std::result::Result<(), String> {
    let m = meter();
    let mut e = Encoder::new();
    e.set_multiplier(mult);
    let a = e.input_word(bits, &m).map_err(|x| x.to_string())?;
    let c = e.input_word(bits, &m).map_err(|x| x.to_string())?;
    e.mark_interface(&a, &m).map_err(|x| x.to_string())?;
    e.mark_interface(&c, &m).map_err(|x| x.to_string())?;
    let p = match mult {
        Multiplier::Booth => e.booth_multiply(&a, &c, &m),
        Multiplier::CarrySave => e.carry_save_multiply(&a, &c, &m),
        Multiplier::Karatsuba => e.karatsuba_multiply(&a, &c, &m),
        _ => e.schoolbook_multiply(&a, &c, &m),
    }
    .map_err(|x| x.to_string())?;
    e.mark_interface(&p, &m).map_err(|x| x.to_string())?;
    let net = e.finish(&m).map_err(|x| x.to_string())?;
    let iface = net.interface().to_vec();
    let mut rng = 0x1234_5678_9abc_def0u64;
    let modulus = 1u64 << (2 * bits);
    for _ in 0..300 {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        let x = rng & ((1u64 << bits) - 1);
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        let y = rng & ((1u64 << bits) - 1);
        let mut input = Vec::with_capacity(2 * bits);
        for i in 0..bits {
            input.push((x >> i) & 1 == 1);
        }
        for i in 0..bits {
            input.push((y >> i) & 1 == 1);
        }
        let witness = net
            .witness_from_input_bits(&input, &mut meter())
            .map_err(|x| x.to_string())?
            .ok_or_else(|| format!("no witness for x={x} y={y}"))?;
        let mut z = 0u64;
        for i in 0..2 * bits {
            if witness[iface[2 * bits + i]] {
                z |= 1 << i;
            }
        }
        if z != (x * y) % modulus {
            return Err(format!(
                "x={x} y={y}: got {z}, want {}",
                (x * y) % modulus
            ));
        }
    }
    Ok(())
}

fn multiplier_name(mult: Multiplier) -> &'static str {
    match mult {
        Multiplier::Karatsuba => "karatsuba",
        Multiplier::CarrySave => "carrysave",
        Multiplier::Booth => "booth",
        Multiplier::Fourier => "fourier",
        _ => "schoolbook",
    }
}

fn main() {
    let mut bits = vec![8usize, 12, 16];
    let mut multiplier_names: Vec<String> = vec!["schoolbook".into(), "karatsuba".into()];
    let mut wanted: Option<Vec<String>> = None;
    let mut minfill_max_bits = 16usize;
    let mut restarts = 1usize;
    let mut exact_budget = 0u64;
    let args: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--bits" => {
                i += 1;
                bits = args[i]
                    .split(',')
                    .filter_map(|s| s.parse().ok())
                    .collect();
            }
            "--multipliers" => {
                i += 1;
                multiplier_names = args[i].split(',').map(|s| s.to_string()).collect();
            }
            "--gadgets" => {
                i += 1;
                wanted = Some(args[i].split(',').map(|s| s.to_string()).collect());
            }
            "--minfill-max-bits" => {
                i += 1;
                minfill_max_bits = args[i].parse().unwrap_or(16);
            }
            "--restarts" => {
                i += 1;
                restarts = args[i].parse().unwrap_or(1);
            }
            "--check-mul" => {
                i += 1;
                let parts: Vec<&str> = args[i].split(',').collect();
                let w: usize = parts[0].parse().unwrap_or(8);
                let mult = match parts.get(1).copied().unwrap_or("schoolbook") {
                    "booth" => Multiplier::Booth,
                    "carrysave" => Multiplier::CarrySave,
                    "karatsuba" => Multiplier::Karatsuba,
                    _ => Multiplier::Schoolbook,
                };
                match check_multiplier(w, mult) {
                    Ok(()) => println!("check-mul {:?} w={}: OK", mult, w),
                    Err(err) => println!("check-mul {:?} w={}: {}", mult, w, err),
                }
                std::process::exit(0);
            }
            "--exact-budget" => {
                i += 1;
                exact_budget = args[i].parse().unwrap_or(0);
            }
            _ => {}
        }
        i += 1;
    }
    for &b in &bits {
        let c = ctx(b);
        for (name, build) in gadgets() {
            if let Some(w) = &wanted {
                if !w.iter().any(|s| s == name) {
                    continue;
                }
            }
            for mn in &multiplier_names {
                let mult = match mn.as_str() {
                    "karatsuba" => Multiplier::Karatsuba,
                    "carrysave" => Multiplier::CarrySave,
                    "booth" => Multiplier::Booth,
                    "fourier" => Multiplier::Fourier,
                    _ => Multiplier::Schoolbook,
                };
                if name.starts_with("mod-") && mn == "karatsuba" && !name.contains("mul") {
                    continue;
                }
                let started = Instant::now();
                let mut encoder = Encoder::new();
                encoder.set_multiplier(mult);
                let built = build(&mut encoder, &c, mult, &meter());
                if let Err(error) = built {
                    println!(
                        "{}",
                        json!({"bits": b, "gadget": name, "multiplier": multiplier_name(mult), "error": error.to_string()})
                    );
                    continue;
                }
                let network = match encoder.finish(&meter()) {
                    Ok(network) => network,
                    Err(error) => {
                        println!(
                            "{}",
                            json!({"bits": b, "gadget": name, "multiplier": multiplier_name(mult), "error": error.to_string()})
                        );
                        continue;
                    }
                };
                let build_seconds = started.elapsed().as_secs_f64();
                let edges = network.edge_count();
                let vertices = network.vertex_count();
                let started = Instant::now();
                let graph = PrimalGraph::from_network(&network);
                let analysis = analyse(
                    &graph,
                    restarts,
                    b <= minfill_max_bits,
                    true,
                );
                let analysis_seconds = started.elapsed().as_secs_f64();
                let pathwidth_ub = pathwidth_bound(
                    &graph,
                    64,
                    &[analysis.min_degree.order.clone(), analysis.min_fill.as_ref().map(|r| r.order.clone()).unwrap_or_default()],
                );
                let exact = if exact_budget > 0 {
                    let (lb, ub, done) = exact_treewidth(&graph, exact_budget);
                    Some((lb, ub, done))
                } else {
                    None
                };
                let best_upper = [
                    Some(analysis.min_degree.width),
                    analysis.min_fill.as_ref().map(|r| r.width),
                    analysis.min_fill_lazy.as_ref().map(|r| r.width),
                ]
                .into_iter()
                .flatten()
                .min();
                println!(
                    "{}",
                    json!({
                        "bits": b,
                        "gadget": name,
                        "multiplier": multiplier_name(mult),
                        "edges": edges,
                        "vertices": vertices,
                        "max_arity": graph.maximum_arity(),
                        "max_degree": network.maximum_degree(),
                        "lower_bound": analysis.lower_bound,
                        "pathwidth_ub": pathwidth_ub,
                        "exact_tw": exact.map(|(lb, ub, done)| json!({"lower": lb, "upper": ub, "proved": done})),
                        "core_mmd_plus": analysis.core_mmd_plus,
                        "min_degree": analysis.min_degree.width,
                        "min_fill": analysis.min_fill.as_ref().map(|r| r.width),
                        "min_fill_lazy": analysis.min_fill_lazy.as_ref().map(|r| r.width),
                        "best_upper": best_upper,
                        "exact": analysis.exact,
                        "seconds": {"build": build_seconds, "analysis": analysis_seconds},
                    })
                );
            }
        }
    }
}
