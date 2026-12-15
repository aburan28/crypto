use crate::ec::{Ctx, Pt, QuadSol};
use crate::seed::SplitMix64;
use std::collections::{BTreeSet, HashMap};

pub const SIGNS2: [(i8, i8); 4] = [(1, 1), (1, -1), (-1, 1), (-1, -1)];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Lab {
    pub x: u64,
    pub y: u64,
    pub u: u64,
    pub v: u64,
}

impl Lab {
    pub fn pt(&self) -> Pt {
        Pt::A(self.x, self.y)
    }
}

#[derive(Clone, Debug)]
pub struct Reject {
    pub part: usize,
    pub cand: u64,
    pub reason: &'static str,
    pub u: u64,
    pub v: u64,
}

#[derive(Clone, Debug)]
pub struct Base {
    pub parts: Vec<Vec<Lab>>,
    pub rejects: Vec<Reject>,
    pub uniform_rejects: u64,
    pub draws: u64,
}

pub fn x_of(p: Pt) -> u64 {
    match p {
        Pt::A(x, _) => x,
        Pt::O => panic!("target is the point at infinity"),
    }
}

/// Labeled points R = [u]G + [v]Q with uniform (u,v) in Z_r^2; infinity and
/// duplicate-x (within a part) rejections are recorded.
pub fn sample_base(cx: &mut Ctx, g: Pt, q: Pt, rng: &mut SplitMix64, sizes: &[usize]) -> Base {
    let r = cx.cv.r;
    let mut parts = Vec::new();
    let mut rejects = Vec::new();
    let mut uniform_rejects = 0u64;
    let mut draws = 0u64;
    for (pi, &sz) in sizes.iter().enumerate() {
        let mut part: Vec<Lab> = Vec::new();
        let mut xs: BTreeSet<u64> = BTreeSet::new();
        while part.len() < sz {
            let (u, ru) = rng.uniform_below(r);
            let (v, rv) = rng.uniform_below(r);
            uniform_rejects += (ru + rv) as u64;
            let cand = draws;
            draws += 1;
            let ug = cx.smul(g, u);
            let vq = cx.smul(q, v);
            match cx.add(ug, vq) {
                Pt::O => rejects.push(Reject { part: pi, cand, reason: "infinity", u, v }),
                Pt::A(x, y) => {
                    if xs.contains(&x) {
                        rejects.push(Reject { part: pi, cand, reason: "duplicate_x", u, v });
                    } else {
                        xs.insert(x);
                        part.push(Lab { x, y, u, v });
                    }
                }
            }
        }
        parts.push(part);
    }
    Base { parts, rejects, uniform_rejects, draws }
}

#[derive(Clone, Debug)]
pub struct Tup {
    pub idx: Vec<usize>,
    pub signs: Vec<i8>,
    pub a: u64,
    /// Coefficient of the public Q: B+1 for anchored, B for standard APS.
    pub bq: u64,
    pub class: &'static str,
    pub d: Option<u64>,
}

impl Tup {
    pub fn key(&self) -> String {
        format!("{:?}|{:?}", self.idx, self.signs)
    }
}

#[derive(Clone, Debug, Default)]
pub struct Out {
    pub roots: Vec<Vec<usize>>,
    pub tuples: Vec<Tup>,
    pub spurious_roots: u64,
    pub table_entries: usize,
}

fn sgn_s(cx: &mut Ctx, e: i8, u: u64) -> u64 {
    if e > 0 {
        u
    } else {
        cx.rneg(u)
    }
}

fn sgn_pt(cx: &mut Ctx, e: i8, p: Pt) -> Pt {
    if e > 0 {
        p
    } else {
        cx.neg(p)
    }
}

fn make_tup(cx: &mut Ctx, idx: Vec<usize>, signs: Vec<i8>, a: u64, bq: u64, anchored: bool) -> Tup {
    if bq == 0 {
        let class = if a != 0 {
            "anomaly"
        } else if anchored {
            "degenerate_B+1=0"
        } else {
            "degenerate_B=0"
        };
        return Tup { idx, signs, a, bq, class, d: None };
    }
    let na = cx.rneg(a);
    let inv = cx.rinv(bq).expect("bq invertible");
    let d = cx.rmul(na, inv);
    Tup { idx, signs, a, bq, class: "informative", d: Some(d) }
}

fn candidates(cx: &mut Ctx, sol: QuadSol, idx: &HashMap<u64, Vec<usize>>, n: usize) -> Vec<usize> {
    let mut c = match sol {
        QuadSol::Roots(ts) => {
            let mut c = Vec::new();
            for t in ts {
                cx.c.hash_probes += 1;
                if let Some(js) = idx.get(&t) {
                    c.extend(js.iter().copied());
                }
            }
            c
        }
        QuadSol::Zero => {
            cx.c.scan_pairs += n as u64;
            (0..n).collect()
        }
        QuadSol::NoRoot => Vec::new(),
    };
    c.sort_unstable();
    c
}

/// Anchored m=3 solver: x1 in V1 iterated, quadratic in x2 with xQ fixed,
/// x2 looked up in V2 by x-coordinate, then all four sign pairs checked by
/// affine group addition against the public Q.
pub fn anchored_solve(cx: &mut Ctx, base: &Base, q: Pt) -> Out {
    let v1 = &base.parts[0];
    let v2 = &base.parts[1];
    let yq = x_of(q);
    let mut idx: HashMap<u64, Vec<usize>> = HashMap::new();
    for (j, l) in v2.iter().enumerate() {
        idx.entry(l.x).or_default().push(j);
    }
    let mut out = Out { table_entries: v2.len(), ..Default::default() };
    for (i, l1) in v1.iter().enumerate() {
        let (a2, a1, a0) = cx.anch_coeffs(l1.x, yq);
        let sol = cx.solve_quad(a2, a1, a0);
        let cands = candidates(cx, sol, &idx, v2.len());
        for j in cands {
            let l2 = v2[j];
            out.roots.push(vec![i, j]);
            let mut hits: Vec<(i8, i8)> = Vec::new();
            for (e1, e2) in SIGNS2 {
                cx.c.sign_checks += 1;
                let p1 = sgn_pt(cx, e1, l1.pt());
                let p2 = sgn_pt(cx, e2, l2.pt());
                let s = cx.add(p1, p2);
                let t = cx.add(s, q);
                if t == Pt::O {
                    hits.push((e1, e2));
                }
            }
            if hits.is_empty() {
                out.spurious_roots += 1;
            }
            for (e1, e2) in hits {
                let ua = sgn_s(cx, e1, l1.u);
                let ub = sgn_s(cx, e2, l2.u);
                let a = cx.radd(ua, ub);
                let va = sgn_s(cx, e1, l1.v);
                let vb = sgn_s(cx, e2, l2.v);
                let b = cx.radd(va, vb);
                let bq = cx.radd(b, 1);
                let t = make_tup(cx, vec![i, j], vec![e1, e2], a, bq, true);
                out.tuples.push(t);
            }
        }
    }
    out
}

/// Standard APS m=3 solver on V1 x V2 x V3 (sign of P1 fixed to +1): quadratic in x3.
pub fn standard_solve(cx: &mut Ctx, base: &Base) -> Out {
    let v1 = &base.parts[0];
    let v2 = &base.parts[1];
    let v3 = &base.parts[2];
    let mut idx: HashMap<u64, Vec<usize>> = HashMap::new();
    for (k, l) in v3.iter().enumerate() {
        idx.entry(l.x).or_default().push(k);
    }
    let mut out = Out { table_entries: v3.len(), ..Default::default() };
    for (i, l1) in v1.iter().enumerate() {
        for (j, l2) in v2.iter().enumerate() {
            let (a2, a1, a0) = cx.std_coeffs(l1.x, l2.x);
            let sol = cx.solve_quad(a2, a1, a0);
            let cands = candidates(cx, sol, &idx, v3.len());
            for k in cands {
                let l3 = v3[k];
                out.roots.push(vec![i, j, k]);
                let mut hits: Vec<(i8, i8)> = Vec::new();
                for (e2, e3) in SIGNS2 {
                    cx.c.sign_checks += 1;
                    let p2 = sgn_pt(cx, e2, l2.pt());
                    let p3 = sgn_pt(cx, e3, l3.pt());
                    let s = cx.add(l1.pt(), p2);
                    let t = cx.add(s, p3);
                    if t == Pt::O {
                        hits.push((e2, e3));
                    }
                }
                if hits.is_empty() {
                    out.spurious_roots += 1;
                }
                for (e2, e3) in hits {
                    let ua = l1.u;
                    let ub = sgn_s(cx, e2, l2.u);
                    let uc = sgn_s(cx, e3, l3.u);
                    let s1 = cx.radd(ua, ub);
                    let a = cx.radd(s1, uc);
                    let va = l1.v;
                    let vb = sgn_s(cx, e2, l2.v);
                    let vc = sgn_s(cx, e3, l3.v);
                    let s2 = cx.radd(va, vb);
                    let bq = cx.radd(s2, vc);
                    let t = make_tup(cx, vec![i, j, k], vec![1, e2, e3], a, bq, false);
                    out.tuples.push(t);
                }
            }
        }
    }
    out
}

/// Independent exhaustive oracle for anchored m=3: S3 zero pairs over V1xV2
/// (algebraic) and group-only relation check e1P1+e2P2+Q=O over all sign pairs.
pub fn anchored_oracle(cx: &mut Ctx, base: &Base, q: Pt) -> Out {
    let v1 = &base.parts[0];
    let v2 = &base.parts[1];
    let yq = x_of(q);
    let mut out = Out { table_entries: v2.len(), ..Default::default() };
    for (i, l1) in v1.iter().enumerate() {
        for (j, l2) in v2.iter().enumerate() {
            if cx.s3(l1.x, l2.x, yq) == 0 {
                out.roots.push(vec![i, j]);
            }
            let mut hits: Vec<(i8, i8)> = Vec::new();
            for (e1, e2) in SIGNS2 {
                let p1 = sgn_pt(cx, e1, l1.pt());
                let p2 = sgn_pt(cx, e2, l2.pt());
                let s = cx.add(p1, p2);
                let t = cx.add(s, q);
                if t == Pt::O {
                    hits.push((e1, e2));
                }
            }
            if hits.is_empty() && out.roots.last() == Some(&vec![i, j]) {
                out.spurious_roots += 1;
            }
            for (e1, e2) in hits {
                let a = {
                    let ua = sgn_s(cx, e1, l1.u);
                    let ub = sgn_s(cx, e2, l2.u);
                    cx.radd(ua, ub)
                };
                let bq = {
                    let va = sgn_s(cx, e1, l1.v);
                    let vb = sgn_s(cx, e2, l2.v);
                    let b = cx.radd(va, vb);
                    cx.radd(b, 1)
                };
                let t = make_tup(cx, vec![i, j], vec![e1, e2], a, bq, true);
                out.tuples.push(t);
            }
        }
    }
    out
}

/// Independent exhaustive oracle for standard APS m=3 on V1 x V2 x V3.
pub fn standard_oracle(cx: &mut Ctx, base: &Base) -> Out {
    let (v1, v2, v3) = (&base.parts[0], &base.parts[1], &base.parts[2]);
    let mut out = Out { table_entries: v3.len(), ..Default::default() };
    for (i, l1) in v1.iter().enumerate() {
        for (j, l2) in v2.iter().enumerate() {
            for (k, l3) in v3.iter().enumerate() {
                if cx.s3(l1.x, l2.x, l3.x) == 0 {
                    out.roots.push(vec![i, j, k]);
                }
                let mut hits: Vec<(i8, i8)> = Vec::new();
                for (e2, e3) in SIGNS2 {
                    let p2 = sgn_pt(cx, e2, l2.pt());
                    let p3 = sgn_pt(cx, e3, l3.pt());
                    let s = cx.add(l1.pt(), p2);
                    let t = cx.add(s, p3);
                    if t == Pt::O {
                        hits.push((e2, e3));
                    }
                }
                if hits.is_empty() && out.roots.last() == Some(&vec![i, j, k]) {
                    out.spurious_roots += 1;
                }
                for (e2, e3) in hits {
                    let a = {
                        let ub = sgn_s(cx, e2, l2.u);
                        let uc = sgn_s(cx, e3, l3.u);
                        let s1 = cx.radd(l1.u, ub);
                        cx.radd(s1, uc)
                    };
                    let bq = {
                        let vb = sgn_s(cx, e2, l2.v);
                        let vc = sgn_s(cx, e3, l3.v);
                        let s1 = cx.radd(l1.v, vb);
                        cx.radd(s1, vc)
                    };
                    let t = make_tup(cx, vec![i, j, k], vec![1, e2, e3], a, bq, false);
                    out.tuples.push(t);
                }
            }
        }
    }
    out
}

/// Independent affine replay: A*G + bq*Q = O and, if recovered, [d]G = Q.
pub fn replay(cx: &mut Ctx, g: Pt, q: Pt, t: &Tup) -> bool {
    let ag = cx.smul(g, t.a);
    let bqq = cx.smul(q, t.bq);
    let rel = cx.add(ag, bqq) == Pt::O;
    let dok = match t.d {
        Some(d) => cx.smul(g, d) == q,
        None => true,
    };
    rel && dok
}

#[derive(Clone, Debug, Default)]
pub struct Cmp {
    pub parity: bool,
    pub roots_match: bool,
    pub tuples_match: bool,
    pub informative_match: bool,
    pub replay_ok: bool,
    pub expected_ok: bool,
    pub anomalies: usize,
    pub missing_roots: Vec<String>,
    pub extra_roots: Vec<String>,
    pub missing_tuples: Vec<String>,
    pub extra_tuples: Vec<String>,
    pub replay_failures: Vec<String>,
    pub informative_solver: Vec<u64>,
    pub informative_oracle: Vec<u64>,
    pub degenerate_solver: usize,
    pub degenerate_oracle: usize,
    pub n_roots_solver: usize,
    pub n_roots_oracle: usize,
    pub n_tuples_solver: usize,
    pub n_tuples_oracle: usize,
}

pub fn compare(sol: &Out, ora: &Out, cx: &mut Ctx, g: Pt, q: Pt, expected: Option<u64>) -> Cmp {
    let rs: BTreeSet<String> = sol.roots.iter().map(|r| format!("{:?}", r)).collect();
    let ro: BTreeSet<String> = ora.roots.iter().map(|r| format!("{:?}", r)).collect();
    let ts: BTreeSet<String> = sol.tuples.iter().map(|t| t.key()).collect();
    let to: BTreeSet<String> = ora.tuples.iter().map(|t| t.key()).collect();
    let mut c = Cmp::default();
    c.missing_roots = ro.difference(&rs).cloned().collect();
    c.extra_roots = rs.difference(&ro).cloned().collect();
    c.missing_tuples = to.difference(&ts).cloned().collect();
    c.extra_tuples = ts.difference(&to).cloned().collect();
    c.roots_match = c.missing_roots.is_empty() && c.extra_roots.is_empty() && sol.roots.len() == rs.len();
    c.tuples_match = c.missing_tuples.is_empty() && c.extra_tuples.is_empty() && sol.tuples.len() == ts.len();
    let isol: BTreeSet<u64> = sol.tuples.iter().filter_map(|t| t.d).collect();
    let ioff: BTreeSet<u64> = ora.tuples.iter().filter_map(|t| t.d).collect();
    c.informative_solver = isol.iter().copied().collect();
    c.informative_oracle = ioff.iter().copied().collect();
    c.informative_match = isol == ioff;
    c.degenerate_solver = sol.tuples.iter().filter(|t| t.class.starts_with("degenerate")).count();
    c.degenerate_oracle = ora.tuples.iter().filter(|t| t.class.starts_with("degenerate")).count();
    c.anomalies = sol.tuples.iter().chain(ora.tuples.iter()).filter(|t| t.class == "anomaly").count();
    c.n_roots_solver = sol.roots.len();
    c.n_roots_oracle = ora.roots.len();
    c.n_tuples_solver = sol.tuples.len();
    c.n_tuples_oracle = ora.tuples.len();
    let mut rep_ok = true;
    for t in sol.tuples.iter().chain(ora.tuples.iter()) {
        if !replay(cx, g, q, t) {
            rep_ok = false;
            c.replay_failures.push(t.key());
        }
    }
    c.replay_ok = rep_ok;
    c.expected_ok = match expected {
        Some(e) => isol.iter().all(|&d| d == e) && ioff.iter().all(|&d| d == e),
        None => true,
    };
    c.parity = c.roots_match && c.tuples_match && c.informative_match && c.replay_ok && c.expected_ok && c.anomalies == 0;
    c
}

/// Group-only sign relations with +Q and with -Q, for the sign-dedup control.
pub fn raw_signs(cx: &mut Ctx, base: &Base, q: Pt) -> (Vec<String>, Vec<String>) {
    let v1 = &base.parts[0];
    let v2 = &base.parts[1];
    let nq = cx.neg(q);
    let mut pos = Vec::new();
    let mut neg = Vec::new();
    for (i, l1) in v1.iter().enumerate() {
        for (j, l2) in v2.iter().enumerate() {
            for (e1, e2) in SIGNS2 {
                let p1 = sgn_pt(cx, e1, l1.pt());
                let p2 = sgn_pt(cx, e2, l2.pt());
                let s = cx.add(p1, p2);
                if cx.add(s, q) == Pt::O {
                    pos.push(format!("{:?}|{:?}", vec![i, j], vec![e1, e2]));
                }
                if cx.add(s, nq) == Pt::O {
                    neg.push(format!("{:?}|{:?}", vec![i, j], vec![e1, e2]));
                }
            }
        }
    }
    (pos, neg)
}

pub fn coord_key(base: &Base, idx: &[usize], signs: &[i8]) -> String {
    let pts: Vec<(u64, u64)> = idx
        .iter()
        .enumerate()
        .map(|(p, &k)| {
            let l = base.parts[p][k];
            (l.x, l.y)
        })
        .collect();
    format!("{:?}|{:?}", pts, signs)
}
