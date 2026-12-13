//! Group the labels by the x-coordinate of their image. A finite x represents
//! one negation orbit (a singleton when y=0). The origin uses the extra slot p.
use super::*;
use evaluate::{basis, curve, point, Plan};

fn key(q: Pt, p: u64) -> usize {
    if q.inf {
        p as usize
    } else {
        q.x as usize
    }
}

// Extend H by v one complete translate at a time. It is safe to track
// membership by x at the start and end of the extension, but not midway.
fn image(plan: &Plan, c: Curve, basis: [Pt; 10]) -> (Vec<bool>, usize, usize) {
    let p = c.f.p;
    let mut seen = vec![false; p as usize + 1];
    seen[p as usize] = true;
    let mut group = vec![INF];
    let mut adds = 0;
    for v in basis {
        if seen[key(v, p)] {
            continue;
        }
        let n = group.len();
        loop {
            let start = group.len() - n;
            let first = plan.add(c, group[start], v);
            adds += 1;
            if seen[key(first, p)] {
                break;
            }
            group.push(first);
            for j in 1..n {
                group.push(plan.add(c, group[start + j], v));
                adds += 1;
            }
            assert!(group.len() <= 2 * p as usize + 1);
        }
        for &q in &group[n..] {
            seen[key(q, p)] = true
        }
    }
    (seen, group.len(), adds)
}

#[derive(Clone, Copy)]
struct Hit {
    h: u8,
    len: u8,
    pure: u8,
    best: i32,
    pure_id: i32,
}
const MISS: Hit = Hit {
    h: 255,
    len: 255,
    pure: 255,
    best: 0,
    pure_id: 0,
};
impl Hit {
    fn insert(&mut self, e: &Entry, id: i32) {
        if e.h > self.h {
            return;
        }
        if e.h < self.h {
            *self = Self { h: e.h, ..MISS };
        }
        let l = e.word.len() as u8;
        if l < self.len {
            self.len = l;
            self.best = id
        }
        if e.extra == 0 && l < self.pure {
            self.pure = l;
            self.pure_id = id
        }
    }
    fn pack(self, s: u64, q: Pt, sign: i32, buf: &mut Vec<u8>) {
        // Little-endian, 16 bytes. O has both coordinates 65535.
        for a in [
            s,
            if q.inf { 65535 } else { q.x },
            if q.inf { 65535 } else { q.y },
        ] {
            buf.extend_from_slice(&(a as u16).to_le_bytes());
        }
        buf.extend_from_slice(&[self.h, self.len]);
        for id in [self.best, self.pure_id] {
            buf.extend_from_slice(&(sign * id).to_le_bytes());
        }
    }
}

#[derive(Default)]
pub(super) struct Row {
    pub s: u64,
    pub branch: bool,
    pub order: usize,
    pub subgroup: usize,
    pub adds: usize,
    pub heights: [usize; 10],
    pub lengths: [usize; 6],
    pub pure: [usize; 7],
    pub examples: verify::Cases,
    pub hard: Vec<(u64, Pt, i32)>,
    pub bytes: Vec<u8>,
    pub zero: String,
}

pub(super) fn scan(g: &Geometry, e: Option<&Extra>, plan: &Plan, entries: &[Entry], s: u64) -> Row {
    let mut row = Row {
        s,
        ..Default::default()
    };
    let c = curve(g, s);
    if c.is_singular() {
        return row;
    }
    let f = c.f;
    let p = f.p;
    let (basis, branch) = basis(g, e, c, s);
    row.branch = branch;
    let (seen, size, adds) = image(plan, c, basis);
    row.subgroup = size;
    row.adds = adds;
    let nodes = plan.nodes(c, basis);
    let atoms: Vec<_> = plan.atoms.iter().map(|v| point(f, v, s)).collect();
    let mut images = Vec::with_capacity(entries.len());
    let mut hits = vec![MISS; p as usize + 1];
    for (k, (entry, &(a, b))) in entries.iter().zip(&plan.pairs).enumerate() {
        let q = plan.add(c, nodes[a], nodes[b]);
        let mut check = INF;
        for &i in &entry.word {
            let w = match i {
                1000 => basis[9],
                -1000 => c.neg(basis[9]),
                _ => atoms[i as usize - 1],
            };
            check = plan.add(c, check, w);
        }
        assert_eq!(q, check, "s={s} orbit={k}");
        images.push(check);
        let sign = if q.y > p / 2 { -1 } else { 1 };
        hits[key(q, p)].insert(entry, sign * (1 + k as i32));
    }
    row.bytes.reserve(16 * p as usize);
    let mut count = 0;
    // Origin first, then increasing x, smaller y first.
    for x in std::iter::once(p).chain(0..p) {
        let mut hit = hits[x as usize];
        let member = seen[x as usize];
        let q = if x == p {
            INF
        } else if let Some(y) = plan.roots[c.rhs(x) as usize] {
            Pt { x, y, inf: false }
        } else {
            assert!(!member && hit.best == 0);
            continue;
        };
        let n = if q.y == 0 { 1 } else { 2 };
        row.order += n;
        if member {
            count += n
        }
        if hit.best == 0 {
            if member {
                hit.h = 254
            }
        } else {
            assert!(member);
            row.heights[hit.h as usize / 2] += n;
            row.lengths[hit.len as usize] += n;
            row.pure[hit.pure.min(6) as usize] += n;
            if hit.len > 3 {
                row.hard.push((s, q, hit.best));
            }
            if hit.len > 3 || hit.pure > 3 {
                row.examples
                    .entry((hit.len, hit.pure))
                    .or_insert((s, q, hit.best));
            }
        }
        hit.pack(s, q, 1, &mut row.bytes);
        if n == 2 {
            hit.pack(s, c.neg(q), -1, &mut row.bytes)
        }
        if s == 0 {
            for t in [q, c.neg(q)].into_iter().take(n) {
                writeln!(
                    row.zero,
                    "{}\t{}\t{}\t{}",
                    coords(t),
                    hit.h,
                    hit.len,
                    if hit.pure == 255 { -1 } else { hit.pure as i32 }
                )
                .unwrap();
            }
        }
    }
    verify::packed(c, s, entries, &images, &seen, &row.bytes);
    assert_eq!(count, size);
    assert_eq!(row.order % size, 0);
    assert_eq!(row.bytes.len(), 16 * row.order);
    assert!((row.order as i64 - p as i64 - 1).pow(2) <= 4 * p as i64);
    row
}
