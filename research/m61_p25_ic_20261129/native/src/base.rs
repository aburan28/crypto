//! Factor bases (PROTOCOL.md "Base") and cofactor projection.

use crate::curve::{ga_get, Point};
use crate::group::Group;
use crate::json::{kv, s, u, J};
use crate::rng::Xs64;
use std::collections::HashSet;

#[derive(Clone, Debug)]
pub enum BaseSpec {
    Root { n: u64 },
    Random { b: usize, seed: u64 },
    Ap { b: usize, seed: u64 },
}

pub struct Base {
    pub spec: BaseSpec,
    /// Unprojected base points.
    pub pts: Vec<Point>,
    /// Working base points ([h]P when projected).
    pub work: Vec<(u64, u64)>,
    pub projected: bool,
    pub setup_ga: u64,
    /// Number of equal-x adjacent pairs in the working base (sorted x).
    pub dup_x: usize,
    /// Lift-valid base points before projection.
    pub candidates: usize,
    /// Indices (in the unprojected base order) of points with [h]P = O, dropped.
    pub dropped: Vec<u64>,
}

/// FNV-1a 64 over the little-endian bytes of the sorted x list.
pub fn fnv1a64_sorted(xs: &[u64]) -> u64 {
    let mut v: Vec<u64> = xs.to_vec();
    v.sort_unstable();
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for x in v {
        for b in x.to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01B3);
        }
    }
    h
}

impl Base {
    pub fn build(grp: &Group, spec: &BaseSpec, project: bool) -> Result<Base, String> {
        let c = &grp.c;
        let f = grp.f;
        let p = f.p;
        let ga0 = ga_get();
        let pts: Vec<Point> = match *spec {
            BaseSpec::Root { n } => {
                if n == 0 || (p - 1) % n != 0 {
                    return Err(format!("root base: n = {} does not divide p - 1", n));
                }
                let z = f.pow(grp.g, (p - 1) / n);
                let mut x = 1u64;
                let mut v = Vec::new();
                for _ in 0..n {
                    if let Some(pt) = c.lift_x(x) {
                        v.push(pt);
                    }
                    x = f.mul(x, z);
                }
                v
            }
            BaseSpec::Random { b, seed } => {
                if b as u64 >= p / 4 {
                    return Err("random base too large".into());
                }
                let mut r = Xs64::new(seed)?;
                let mut taken = HashSet::new();
                let mut v = Vec::with_capacity(b);
                while v.len() < b {
                    let x = r.next() % p;
                    if taken.contains(&x) {
                        continue;
                    }
                    if let Some(pt) = c.lift_x(x) {
                        taken.insert(x);
                        v.push(pt);
                    }
                }
                v
            }
            BaseSpec::Ap { b, seed } => {
                let mut r = Xs64::new(seed)?;
                let g0 = loop {
                    let x = r.next() % p;
                    if let Some(pt) = c.lift_x(x) {
                        break pt;
                    }
                };
                let mut v = Vec::with_capacity(b);
                let mut cur = g0;
                for i in 1..=b {
                    if i > 1 {
                        cur = c.add(cur, g0);
                    }
                    if cur == Point::Inf {
                        return Err("ap base hit the point at infinity".into());
                    }
                    v.push(cur);
                }
                v
            }
        };
        if pts.len() < 4 {
            return Err("base has fewer than 4 points".into());
        }
        let projected = project && grp.h > 1;
        let mut work = Vec::with_capacity(pts.len());
        let mut kept = Vec::with_capacity(pts.len());
        let mut dropped = Vec::new();
        for (idx, &pt) in pts.iter().enumerate() {
            if !c.on_curve(pt) {
                return Err("base point not on the curve".into());
            }
            let q = if projected { c.mul(pt, grp.h) } else { pt };
            match q {
                Point::Aff(x, y) => {
                    work.push((x, y));
                    kept.push(pt);
                }
                // [h]P = O: P has no component in the order-r subgroup (log mod r is 0);
                // it is dropped from the working base and recorded.
                Point::Inf => dropped.push(idx as u64),
            }
        }
        let candidates = pts.len();
        let pts = kept;
        if pts.len() < 4 {
            return Err("base has fewer than 4 points after projection".into());
        }
        let mut xs: Vec<u64> = work.iter().map(|w| w.0).collect();
        xs.sort_unstable();
        let dup_x = xs.windows(2).filter(|w| w[0] == w[1]).count();
        Ok(Base { spec: spec.clone(), pts, work, projected, setup_ga: ga_get() - ga0, dup_x, candidates, dropped })
    }

    pub fn b(&self) -> usize {
        self.work.len()
    }

    pub fn json_fields(&self) -> Vec<(String, J)> {
        let (kind, n) = match self.spec {
            BaseSpec::Root { n } => ("root", J::U(n as u128)),
            BaseSpec::Random { .. } => ("random", J::Null),
            BaseSpec::Ap { .. } => ("ap", J::Null),
        };
        let seed = match self.spec {
            BaseSpec::Root { .. } => J::Null,
            BaseSpec::Random { seed, .. } | BaseSpec::Ap { seed, .. } => J::U(seed as u128),
        };
        let xs: Vec<u64> = self
            .pts
            .iter()
            .map(|p| match p {
                Point::Aff(x, _) => *x,
                Point::Inf => 0,
            })
            .collect();
        let wx: Vec<u64> = self.work.iter().map(|w| w.0).collect();
        vec![
            kv("base", s(kind)),
            kv("n", n),
            kv("base_seed", seed),
            kv("B", u(self.b() as u64)),
            kv("base_projected", J::B(self.projected)),
            kv("base_points_before_projection", u(self.candidates as u64)),
            kv("projected_to_infinity_dropped", J::A(self.dropped.iter().map(|&i| u(i)).collect())),
            kv("x_digest_fnv1a64", J::S(format!("{:016x}", fnv1a64_sorted(&xs)))),
            kv("working_x_digest_fnv1a64", J::S(format!("{:016x}", fnv1a64_sorted(&wx)))),
            kv("working_base_dup_x_pairs", u(self.dup_x as u64)),
            kv("base_setup_ga", u(self.setup_ga)),
        ]
    }
}
