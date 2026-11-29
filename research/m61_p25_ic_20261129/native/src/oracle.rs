//! Generic 2+2 meet-in-the-middle decomposition oracle (PROTOCOL.md "Oracle 2+2").

use crate::curve::Curve;
use crate::field::Fp;
use std::collections::BTreeSet;

pub const XMASK: u64 = (1u64 << 61) - 1;
pub const PAR: u64 = 1u64 << 61;
pub const SNEG: u64 = 1u64 << 62;

/// A canonical decomposition: four (index, sign) pairs sorted by index.
pub type Decomp = [(u32, i8); 4];

/// Table entry A = P_i + s P_j. `xf` packs x (61 bits), the y-parity bit (bit 61)
/// and s = -1 (bit 62). y is stored because the per-target pass needs A itself.
#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct Entry {
    pub xf: u64,
    pub y: u64,
    pub i: u32,
    pub j: u32,
}

impl Entry {
    #[inline(always)]
    pub fn x(&self) -> u64 {
        self.xf & XMASK
    }
    #[inline(always)]
    pub fn s(&self) -> i8 {
        if self.xf & SNEG != 0 {
            -1
        } else {
            1
        }
    }
}

pub struct Table {
    pub e: Vec<Entry>,
    slots: Vec<u64>,
    mask: usize,
    shift: u32,
    pub b: usize,
    /// Pairs whose sum was the point at infinity (only possible with equal x).
    pub inf_skipped: u64,
    /// Pairs whose sum was a doubling (equal points).
    pub dbl_cases: u64,
    pub distinct_x: usize,
}

#[inline(always)]
fn hpos(x: u64, shift: u32) -> usize {
    (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> shift) as usize
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn prefetch<T>(p: *const T) {
    // SAFETY: prefetch is a hint and never faults, whatever the address.
    unsafe { std::arch::x86_64::_mm_prefetch(p as *const i8, std::arch::x86_64::_MM_HINT_T0) }
}

#[cfg(not(target_arch = "x86_64"))]
#[inline(always)]
fn prefetch<T>(_p: *const T) {}

const CH: usize = 512;

pub struct Scratch {
    d: Vec<u64>,
    pref: Vec<u64>,
    x1: Vec<u64>,
    x2: Vec<u64>,
    l1: Vec<u64>,
    l2: Vec<u64>,
}

impl Default for Scratch {
    fn default() -> Self {
        Scratch {
            d: vec![0; CH],
            pref: vec![0; CH],
            x1: vec![0; CH],
            x2: vec![0; CH],
            l1: vec![0; CH],
            l2: vec![0; CH],
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct QStats {
    /// Hash probes performed.
    pub probes: u64,
    /// Subtractions skipped because R = +-A_e (D would be O or 2A_e).
    pub skips: u64,
    /// Table matches examined (x(D) equal to an entry's x).
    pub matches: u64,
    /// Matches rejected because {i,j} and {k,l} intersect.
    pub overlap_rejected: u64,
}

impl std::ops::AddAssign for QStats {
    fn add_assign(&mut self, o: QStats) {
        self.probes += o.probes;
        self.skips += o.skips;
        self.matches += o.matches;
        self.overlap_rejected += o.overlap_rejected;
    }
}

pub fn canonical(mut t: Decomp) -> Decomp {
    t.sort_unstable();
    t
}

impl Table {
    /// Build the table of all A = P_i + s P_j, i < j, s = +-1 (charged B(B-1) GA).
    pub fn build(c: &Curve, pts: &[(u64, u64)]) -> Table {
        let f = c.f;
        let b = pts.len();
        assert!(b >= 2 && b < (1 << 31));
        let total = b * (b - 1);
        assert!(total < u32::MAX as usize - 1, "table too large for u32 slot indices");
        let mut e: Vec<Entry> = Vec::with_capacity(total);
        let mut den = vec![0u64; b];
        let mut pref = vec![0u64; b];
        let mut inf_skipped = 0u64;
        let mut dbl_cases = 0u64;
        let mk = |x: u64, y: u64, i: usize, j: usize, s: i8| Entry {
            xf: x | if f.parity(y) == 1 { PAR } else { 0 } | if s < 0 { SNEG } else { 0 },
            y,
            i: i as u32,
            j: j as u32,
        };
        for i in 0..b {
            let (xi, yi) = pts[i];
            let m = b - i - 1;
            if m == 0 {
                break;
            }
            let mut acc = 1u64;
            for t in 0..m {
                let d = f.sub(pts[i + 1 + t].0, xi);
                let d = if d == 0 { 1 } else { d };
                den[t] = d;
                pref[t] = acc;
                acc = f.mul(acc, d);
            }
            let mut inv = f.inv(acc);
            for t in (0..m).rev() {
                let iv = f.mul(inv, pref[t]);
                inv = f.mul(inv, den[t]);
                den[t] = iv;
            }
            for t in 0..m {
                let j = i + 1 + t;
                let (xj, yj) = pts[j];
                if xj == xi {
                    // P_j = +-P_i: one sign is a doubling, the other is O.
                    for s in [1i8, -1] {
                        let yq = if s > 0 { yj } else { f.neg(yj) };
                        if yq == yi && yi != 0 {
                            let num = f.add(f.mul(3, f.sqr(xi)), c.a);
                            let l = f.mul(num, f.inv(f.add(yi, yi)));
                            let x3 = f.sub(f.sqr(l), f.add(xi, xi));
                            let y3 = f.sub(f.mul(l, f.sub(xi, x3)), yi);
                            e.push(mk(x3, y3, i, j, s));
                            dbl_cases += 1;
                        } else {
                            inf_skipped += 1;
                        }
                    }
                    continue;
                }
                let iv = den[t];
                let l = f.mul(f.sub(yj, yi), iv);
                let x3 = f.sub(f.sub(f.sqr(l), xi), xj);
                let y3 = f.sub(f.mul(l, f.sub(xi, x3)), yi);
                e.push(mk(x3, y3, i, j, 1));
                let l = f.mul(f.neg(f.add(yj, yi)), iv);
                let x3 = f.sub(f.sub(f.sqr(l), xi), xj);
                let y3 = f.sub(f.mul(l, f.sub(xi, x3)), yi);
                e.push(mk(x3, y3, i, j, -1));
            }
        }
        e.sort_unstable_by_key(|en| (en.x(), en.i, en.j, en.xf));
        let mut cap = 2usize;
        while cap < 2 * e.len() {
            cap <<= 1;
        }
        let shift = 64 - cap.trailing_zeros();
        let mask = cap - 1;
        let mut slots = vec![0u64; cap];
        let mut distinct_x = 0;
        let mut idx = 0;
        while idx < e.len() {
            let x = e[idx].x();
            let mut pos = hpos(x, shift);
            while slots[pos] != 0 {
                pos = (pos + 1) & mask;
            }
            slots[pos] = ((x as u32 as u64) << 32) | (idx as u64 + 1);
            distinct_x += 1;
            let mut n = idx + 1;
            while n < e.len() && e[n].x() == x {
                n += 1;
            }
            idx = n;
        }
        Table { e, slots, mask, shift, b, inf_skipped, dbl_cases, distinct_x }
    }

    #[inline(always)]
    fn lookup(&self, x: u64) -> Option<usize> {
        let mut pos = hpos(x, self.shift);
        let fp = x as u32;
        loop {
            let s = self.slots[pos];
            if s == 0 {
                return None;
            }
            if (s >> 32) as u32 == fp {
                let idx = (s as u32 - 1) as usize;
                if self.e[idx].x() == x {
                    return Some(idx);
                }
            }
            pos = (pos + 1) & self.mask;
        }
    }

    /// Charged GA per target (exact, by definition): 2 B (B - 1).
    pub fn per_target_ga(&self) -> u64 {
        2 * self.b as u64 * (self.b as u64 - 1)
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn hit(&self, f: Fp, rx: u64, ry: u64, xd: u64, l: u64, t: i8, e: &Entry, start: usize, out: &mut BTreeSet<Decomp>, st: &mut QStats) {
        let yd = f.sub(f.mul(l, f.sub(rx, xd)), ry);
        let mut c = start;
        while c < self.e.len() && self.e[c].x() == xd {
            let ec = &self.e[c];
            st.matches += 1;
            c += 1;
            if ec.i == e.i || ec.i == e.j || ec.j == e.i || ec.j == e.j {
                st.overlap_rejected += 1;
                continue;
            }
            let uu: i8 = if ec.y == yd { 1 } else { -1 };
            let d: Decomp = [(e.i, t), (e.j, t * e.s()), (ec.i, uu), (ec.j, uu * ec.s())];
            out.insert(canonical(d));
        }
    }

    /// Run the 2+2 oracle on target R = (rx, ry). Decompositions are inserted
    /// into `out` (canonical, deduplicated). The charged cost is per_target_ga().
    pub fn query(&self, f: Fp, rx: u64, ry: u64, sc: &mut Scratch, out: &mut BTreeSet<Decomp>) -> QStats {
        let mut st = QStats::default();
        let n = self.e.len();
        let mut start = 0;
        while start < n {
            let m = CH.min(n - start);
            let ch = &self.e[start..start + m];
            let mut acc = 1u64;
            for (t, en) in ch.iter().enumerate() {
                let d = f.sub(en.x(), rx);
                let d = if d == 0 { 1 } else { d };
                sc.d[t] = d;
                sc.pref[t] = acc;
                acc = f.mul(acc, d);
            }
            let mut inv = f.inv(acc);
            for t in (0..m).rev() {
                let iv = f.mul(inv, sc.pref[t]);
                inv = f.mul(inv, sc.d[t]);
                sc.d[t] = iv;
            }
            for (t, en) in ch.iter().enumerate() {
                let xe = en.x();
                if xe == rx {
                    continue;
                }
                let iv = sc.d[t];
                let rxe = f.add(rx, xe);
                // t = +1: D = R - A = R + (x_e, -y_e)
                let l1 = f.mul(f.neg(f.add(en.y, ry)), iv);
                let x1 = f.sub(f.sqr(l1), rxe);
                // t = -1: D = R + A
                let l2 = f.mul(f.sub(en.y, ry), iv);
                let x2 = f.sub(f.sqr(l2), rxe);
                sc.l1[t] = l1;
                sc.l2[t] = l2;
                sc.x1[t] = x1;
                sc.x2[t] = x2;
                prefetch(self.slots.as_ptr().wrapping_add(hpos(x1, self.shift)));
                prefetch(self.slots.as_ptr().wrapping_add(hpos(x2, self.shift)));
            }
            for (t, en) in ch.iter().enumerate() {
                if en.x() == rx {
                    st.skips += 2;
                    continue;
                }
                st.probes += 2;
                let x1 = sc.x1[t];
                if let Some(idx) = self.lookup(x1) {
                    self.hit(f, rx, ry, x1, sc.l1[t], 1, en, idx, out, &mut st);
                }
                let x2 = sc.x2[t];
                if let Some(idx) = self.lookup(x2) {
                    self.hit(f, rx, ry, x2, sc.l2[t], -1, en, idx, out, &mut st);
                }
            }
            start += m;
        }
        st
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::base::{Base, BaseSpec};
    use crate::curve::Point;
    use crate::group::{generator, Group};
    use crate::rng::Xs64;

    fn signed_pts(base: &Base) -> Vec<Point> {
        base.work.iter().map(|&(x, y)| Point::Aff(x, y)).collect()
    }

    fn check_decomp(c: &Curve, pts: &[Point], d: &Decomp, r: Point) -> bool {
        let terms: Vec<(Point, i8)> = d.iter().map(|&(i, s)| (pts[i as usize], s)).collect();
        let idx: BTreeSet<u32> = d.iter().map(|t| t.0).collect();
        idx.len() == 4 && c.signed_sum(&terms) == r
    }

    #[test]
    fn planted_found_k17_root102() {
        let grp = Group::new(17).unwrap();
        let base = Base::build(&grp, &BaseSpec::Root { n: 102 }, true).unwrap();
        let tab = Table::build(&grp.c, &base.work);
        let pts = signed_pts(&base);
        let mut rng = Xs64::new(3).unwrap();
        let mut sc = Scratch::default();
        let b = base.b() as u64;
        let mut found = 0;
        let mut tried = 0;
        while tried < 16 {
            let mut idx = BTreeSet::new();
            while idx.len() < 4 {
                idx.insert(rng.below(b) as u32);
            }
            let d: Vec<(u32, i8)> = idx.iter().map(|&i| (i, if rng.next() >> 63 == 1 { -1 } else { 1 })).collect();
            let d: Decomp = [d[0], d[1], d[2], d[3]];
            let terms: Vec<(Point, i8)> = d.iter().map(|&(i, s)| (pts[i as usize], s)).collect();
            let r = grp.c.signed_sum(&terms);
            let Point::Aff(rx, ry) = r else { continue };
            tried += 1;
            let mut out = BTreeSet::new();
            tab.query(grp.f, rx, ry, &mut sc, &mut out);
            if out.contains(&canonical(d)) {
                found += 1;
            }
            for o in &out {
                assert!(check_decomp(&grp.c, &pts, o, r));
            }
        }
        assert_eq!(found, 16);
    }

    /// Exhaustive cross-check: the oracle returns exactly the brute-force set.
    #[test]
    fn oracle_equals_bruteforce_small() {
        for project in [true, false] {
            let grp = Group::new(17).unwrap();
            let base = Base::build(&grp, &BaseSpec::Random { b: 14, seed: 11 }, project).unwrap();
            let gen = generator(&grp, project).unwrap();
            let pts = signed_pts(&base);
            let tab = Table::build(&grp.c, &base.work);
            let c = &grp.c;
            let b = pts.len();
            let mut all: Vec<(Decomp, Point)> = Vec::new();
            for i in 0..b {
                for j in i + 1..b {
                    for k in j + 1..b {
                        for l in k + 1..b {
                            for m in 0..16u32 {
                                let sg = |bit: u32| if (m >> bit) & 1 == 1 { -1i8 } else { 1 };
                                let d: Decomp = [(i as u32, sg(0)), (j as u32, sg(1)), (k as u32, sg(2)), (l as u32, sg(3))];
                                let terms: Vec<(Point, i8)> = d.iter().map(|&(a, s)| (pts[a as usize], s)).collect();
                                all.push((d, c.signed_sum(&terms)));
                            }
                        }
                    }
                }
            }
            let mut rng = Xs64::new(77).unwrap();
            let mut sc = Scratch::default();
            for trial in 0..60 {
                // half the targets are planted sums, half random multiples of G
                let r = if trial % 2 == 0 {
                    all[(rng.next() % all.len() as u64) as usize].1
                } else {
                    c.mul(gen.g, rng.range1(gen.n_eff))
                };
                let Point::Aff(rx, ry) = r else { continue };
                let mut out = BTreeSet::new();
                tab.query(grp.f, rx, ry, &mut sc, &mut out);
                let brute: BTreeSet<Decomp> = all.iter().filter(|(_, s)| *s == r).map(|(d, _)| *d).collect();
                // Pairs with A = O (equal working x) are not in the table; the
                // brute set restricted to decompositions without such a pair split is
                // still found via another pairing, so equality holds unless dup_x > 0.
                if base.dup_x == 0 {
                    assert_eq!(out, brute, "project={} trial={}", project, trial);
                } else {
                    assert!(out.is_subset(&brute));
                }
            }
        }
    }
}
