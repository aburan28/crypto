//! Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Factor-Base Smoothness Oracle
//! (`P_B(x) mod T_U`)!
//!
//! Precomputes `P_B(x) = prod_{x_i in B} (x - x_i)` once in cold setup (fully charged to cold FPM),
//! builds a binary subproduct tree `T_U` over `M`-candidate batches `u_1, ..., u_M`, propagates
//! `P_B(x)` down the remainder tree to obtain `r_j(x) = P_B(x) mod u_j(x)` for all `j` in batch,
//! extracts `g_j = gcd(r_j, u_j)` (the exact `B`-smooth divisor!) and cofactor `c_j = u_j / g_j`,
//! and classifies `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP` WITHOUT per-candidate `x^p mod u_j`
//! or Cantor-Zassenhaus on non-surviving candidates!

use crate::field::{fp_mul, fp_neg, fp_sqr, fp_sub, FieldTables, OpCounter, SplitMix64};
use crate::poly::{cz_roots, is_irreducible_quadratic, quad_roots_det, BigPoly, Poly};

/// Precomputed factor-base product polynomial `P_B(x) = prod_{x_i in B} (x - x_i)`.
#[derive(Clone, Debug)]
pub struct FactorBaseProduct {
    pub p: u64,
    pub fb_size: usize,
    pub poly: BigPoly,
}

impl FactorBaseProduct {
    /// Build `P_B(x)` via a balanced binary product tree, charging EVERY op to `ops`.
    pub fn build(p: u64, fb_xs: &[u64], ops: &mut OpCounter) -> Self {
        if fb_xs.is_empty() {
            return Self {
                p,
                fb_size: 0,
                poly: BigPoly { c: vec![1] },
            };
        }
        let mut layer: Vec<BigPoly> = fb_xs.iter().map(|&x| BigPoly::x_minus(x, p)).collect();
        while layer.len() > 1 {
            let mut next = Vec::with_capacity(layer.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < layer.len() {
                next.push(layer[i].mul(&layer[i + 1], p, ops));
                i += 2;
            }
            if i < layer.len() {
                next.push(layer[i].clone());
            }
            layer = next;
        }
        Self {
            p,
            fb_size: fb_xs.len(),
            poly: layer.pop().unwrap(),
        }
    }
}

/// Classification outcome of a single candidate `u_j(x)` from `r_j = P_B(x) mod u_j(x)`.
#[derive(Clone, Debug, PartialEq, Eq)]
#[allow(clippy::large_enum_variant)]
pub enum RemTreeHit {
    /// `deg c_j == 0`: all 5 roots lie in `B`!
    ZeroLp { fb_roots: Vec<u64> },
    /// `deg c_j == 1`: 4 roots in `B`, 1 degree-1 large prime `lp_x`.
    Deg1OneLp { fb_roots: Vec<u64>, lp_x: u64 },
    /// `deg c_j == 2, chi(disc) == +1`: 3 roots in `B`, 2 degree-1 large primes `(lp1, lp2)`.
    Deg1TwoLp {
        fb_roots: Vec<u64>,
        lp1_x: u64,
        lp2_x: u64,
    },
    /// `deg c_j == 2, chi(disc) == -1`: 3 roots in `B`, 1 irreducible quadratic LP `q_lp`.
    QuadOneLp { fb_roots: Vec<u64>, q_lp: Poly },
    /// `deg c_j >= 3` or repeated/degenerate cofactor: rejected.
    Rejected,
}

/// Recursive binary subproduct tree `T_U` over a batch of monic candidate polynomials `u_1..u_M`.
enum SubTree {
    Leaf {
        idx: usize,
        poly: BigPoly,
    },
    Node {
        poly: BigPoly,
        left: Box<SubTree>,
        right: Box<SubTree>,
    },
}

impl SubTree {
    fn poly(&self) -> &BigPoly {
        match self {
            Self::Leaf { poly, .. } | Self::Node { poly, .. } => poly,
        }
    }

    fn build(polys: &[Poly], offset: usize, p: u64, ops: &mut OpCounter) -> Self {
        debug_assert!(!polys.is_empty());
        if polys.len() == 1 {
            return Self::Leaf {
                idx: offset,
                poly: BigPoly::from_poly(&polys[0]),
            };
        }
        let mid = polys.len() / 2;
        let left = Box::new(Self::build(&polys[..mid], offset, p, ops));
        let right = Box::new(Self::build(&polys[mid..], offset + mid, p, ops));
        let poly = left.poly().mul(right.poly(), p, ops);
        Self::Node { poly, left, right }
    }

    fn propagate(&self, rem: BigPoly, p: u64, ops: &mut OpCounter, out: &mut [Poly]) {
        match self {
            Self::Leaf { idx, poly } => {
                let leaf_rem = if rem.c.len() >= poly.c.len() {
                    rem.rem_monic(poly, p, ops)
                } else {
                    rem
                };
                out[*idx] = leaf_rem.to_poly(p);
            }
            Self::Node { left, right, .. } => {
                let r_left = if rem.c.len() >= left.poly().c.len() {
                    rem.rem_monic(left.poly(), p, ops)
                } else {
                    rem.clone()
                };
                let r_right = if rem.c.len() >= right.poly().c.len() {
                    rem.rem_monic(right.poly(), p, ops)
                } else {
                    rem
                };
                left.propagate(r_left, p, ops, out);
                right.propagate(r_right, p, ops, out);
            }
        }
    }
}

/// Evaluate `r_j(x) = P_B(x) mod u_j(x)` for a batch of `M` monic polynomials `u_1, ..., u_M`
/// using a Bernstein subproduct/remainder tree (`P_B(x) mod T_U`).
pub fn batch_remainders_pb_mod_u(
    pb: &FactorBaseProduct,
    us: &[Poly],
    ops: &mut OpCounter,
) -> Vec<Poly> {
    if us.is_empty() {
        return Vec::new();
    }
    let p = pb.p;
    let tree = SubTree::build(us, 0, p, ops);
    let root_rem = if pb.poly.c.len() >= tree.poly().c.len() {
        pb.poly.rem_monic(tree.poly(), p, ops)
    } else {
        pb.poly.clone()
    };
    let mut out = vec![Poly::ZERO; us.len()];
    tree.propagate(root_rem, p, ops, &mut out);
    out
}

/// Batch classify `M` degree-5 Mumford polynomials `u_1..u_M` using `P_B(x) mod T_U`:
/// - `allow_deg1_lp`: emit `Deg1OneLp` and `Deg1TwoLp`
/// - `allow_quad_lp`: emit `QuadOneLp`
///
/// Only surviving candidates invoke `cz_roots` on `g_j` (which is guaranteed squarefree & split!).
pub fn batch_classify_remtree(
    pb: &FactorBaseProduct,
    us: &[Poly],
    tab: &FieldTables,
    rng: &mut SplitMix64,
    allow_deg1_lp: bool,
    allow_quad_lp: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeHit> {
    let p = pb.p;
    let rems = batch_remainders_pb_mod_u(pb, us, ops);
    let mut hits = Vec::with_capacity(us.len());

    for (u, rem) in us.iter().zip(rems.iter()) {
        let deg_u = u.deg();
        if deg_u <= 0 {
            hits.push(RemTreeHit::Rejected);
            continue;
        }
        // When `P_B(x) mod u(x) == 0`, `u(x)` divides `P_B(x)` completely => `g = u` (exact `0LP`!).
        let g = if rem.is_zero() {
            *u
        } else {
            u.gcd_monic(rem, p, ops)
        };
        let deg_g = g.deg();
        let deg_c = deg_u - deg_g;
        if deg_c > 2 {
            hits.push(RemTreeHit::Rejected);
            continue;
        }
        let cof = if deg_c == 0 {
            Poly::constant(1, p)
        } else {
            u.div_exact_monic(&g, p, ops)
        };
        if deg_c == 0 {
            if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                if roots.len() == deg_u as usize {
                    hits.push(RemTreeHit::ZeroLp { fb_roots: roots });
                    continue;
                }
            }
            hits.push(RemTreeHit::Rejected);
        } else if deg_c == 1 && allow_deg1_lp {
            let lp_x = fp_neg(p, cof.c[0], ops);
            if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                if roots.len() == deg_g as usize && !roots.contains(&lp_x) {
                    hits.push(RemTreeHit::Deg1OneLp {
                        fb_roots: roots,
                        lp_x,
                    });
                    continue;
                }
            }
            hits.push(RemTreeHit::Rejected);
        } else if deg_c == 2 {
            let disc = fp_sub(
                p,
                fp_sqr(p, cof.c[1], ops),
                fp_mul(p, 4 % p, cof.c[0], ops),
                ops,
            );
            let chi = tab.legendre_charged(disc, ops);
            if chi == 1 && allow_deg1_lp {
                if let Some([lp1, lp2]) = quad_roots_det(&cof, tab, ops) {
                    if lp1 != lp2 {
                        if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                            if roots.len() == deg_g as usize
                                && !roots.contains(&lp1)
                                && !roots.contains(&lp2)
                            {
                                hits.push(RemTreeHit::Deg1TwoLp {
                                    fb_roots: roots,
                                    lp1_x: lp1,
                                    lp2_x: lp2,
                                });
                                continue;
                            }
                        }
                    }
                }
            } else if chi == -1 && allow_quad_lp && is_irreducible_quadratic(&cof, tab, ops) {
                if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                    if roots.len() == deg_g as usize {
                        hits.push(RemTreeHit::QuadOneLp {
                            fb_roots: roots,
                            q_lp: cof,
                        });
                        continue;
                    }
                }
            }
            hits.push(RemTreeHit::Rejected);
        } else {
            hits.push(RemTreeHit::Rejected);
        }
    }
    hits
}

/// Telemetry record for the Bernstein Remainder-Tree batch-size crossover microbenchmark.
#[derive(Clone, Debug)]
pub struct RemTreeCrossoverRow {
    pub p: u64,
    pub fb_size: usize,
    pub batch_size: usize,
    pub n_candidates: usize,
    pub setup_fpm: u64,
    pub batch_fpm: u64,
    pub total_fpm: u64,
    pub hits_0lp: usize,
    pub hits_1lp: usize,
    pub hits_2lp: usize,
    pub hits_quad1lp: usize,
    pub fpm_per_candidate: f64,
    pub fpm_per_relation: f64,
}
