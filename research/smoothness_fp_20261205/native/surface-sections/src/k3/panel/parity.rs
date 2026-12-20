//! Necessary trace conditions by quadratic characters on the cubic root curve.
use super::*;
struct Space {
    rows: Vec<Vec<u64>>,
    work: Vec<u64>,
    rank: usize,
}
impl Space {
    fn new(n: usize) -> Self {
        Self {
            rows: vec![vec![]; n],
            work: vec![0; n.div_ceil(64)],
            rank: 0,
        }
    }
    fn add(&mut self, mask: u64, ids: &[usize]) {
        self.work.fill(0);
        self.work[0] = mask;
        for &i in ids {
            let j = i + 9;
            self.work[j / 64] ^= 1 << (j % 64);
        }
        for k in (0..self.work.len()).rev() {
            while self.work[k] != 0 {
                let pivot = k * 64 + 63 - self.work[k].leading_zeros() as usize;
                let row = &mut self.rows[pivot];
                if row.is_empty() {
                    row.extend_from_slice(&self.work[..=k]);
                    self.rank += 1;
                    return;
                }
                for (v, x) in self.work.iter_mut().zip(row) {
                    *v ^= *x;
                }
            }
        }
    }
    fn masks(&self) -> Vec<u64> {
        (0u64..256)
            .filter(|v| {
                self.rows[..8]
                    .iter()
                    .all(|row| row.is_empty() || (row[0] & v).count_ones() % 2 == 0)
            })
            .collect()
    }
}
pub(super) fn measure(g: &Geometry) -> Vec<u64> {
    let f = g.short.f;
    let p = f.p;
    // The eight low bits encode the trace modulo 2E8. Bit 8 is
    // the common value on a split divisor of x minus a quartic.
    let mut points = vec![];
    let mut triples = vec![];
    let mut seen = HashMap::new();
    let mut pairs = vec![];
    for s in 0..p {
        let a = eval(f, &g.alpha, s);
        let curve = g.short.fibre(s);
        if curve.is_singular() {
            continue;
        }
        let start = points.len();
        for x in 0..p {
            if !(x * x * x + curve.a * x + curve.b).is_multiple_of(p) {
                continue;
            }
            let id = points.len();
            points.push((s, x));
            if a == 0 {
                continue;
            }
            let key = (
                f.mul(f.neg(eval(f, &g.beta, s)), f.inv(a)),
                f.mul(x, f.inv(f.pow(a, 2))),
            );
            let mut bits = 0;
            for (i, r) in g.roots.iter().enumerate() {
                let delta = f.sub(value(f, r, s).x, x);
                let test = if delta != 0 {
                    delta
                } else {
                    f.add(f.mul(3, f.pow(x, 2)), curve.a)
                };
                if f.legendre(test) < 0 {
                    bits |= 1 << i;
                }
            }
            if let Some((j, b)) = seen.insert(key, (id, bits)) {
                assert_eq!(bits, b);
                pairs.push((bits, [j, id]));
            } else if f.add(
                f.add(g.beta[1], f.mul(key.0, g.alpha[1])),
                f.mul(f.mul(2, s), f.add(g.beta[2], f.mul(key.0, g.alpha[2]))),
            ) == 0
            {
                pairs.push((bits, [id, id]));
            }
        }
        if points.len() == start + 3 {
            triples.push([start, start + 1, start + 2]);
        }
    }
    let n = 9 + points.len();
    let mut space = Space::new(n);
    for (bits, ids) in pairs {
        space.add(bits, &ids);
    }
    for ids in triples {
        space.add(0, &ids);
    }
    let mut rng = crate::SplitMix64::new(7004);
    let mut buckets = vec![[0usize; 12]; p as usize];
    let mut count = vec![0u8; p as usize];
    let inv: Vec<_> = (0..p).map(|v| f.pow(v, p - 2)).collect();
    let mut relations = 0;
    let mut plateau = 0;
    let mut trials = 0;
    // Discovery heuristic only. A missing relation can only enlarge the
    // candidate set. No certificate depends on attaining maximal rank.
    while plateau < 150 && trials < 200000 {
        trials += 1;
        // Quartics through four points form a pencil. A bucket of eight
        // more distinct points gives the complete degree-twelve divisor.
        let mut anchors = vec![];
        let mut ids = vec![];
        while anchors.len() < 4 {
            let i = rng.below(points.len() as u64) as usize;
            let (s, x) = points[i];
            if anchors.iter().all(|&(u, _)| s != u) {
                anchors.push((s, x));
                ids.push(i);
            }
        }
        let c = interpolate(f, &anchors);
        let mut h = vec![1];
        for (u, _) in anchors {
            h = crate::intrinsic::product(f, &h, &[f.neg(u), 1]);
        }
        count.fill(0);
        let quick = |c: &[u64], s: u64| c.iter().rev().fold(0, |v, &x| (v * s + x) % p);
        for (i, &(s, x)) in points.iter().enumerate() {
            let d = quick(&h, s);
            if d == 0 {
                continue;
            }
            let j = ((p + x - quick(&c, s)) * inv[d as usize] % p) as usize;
            buckets[j][count[j] as usize] = i;
            count[j] += 1;
            if count[j] == 8 {
                buckets[j][8..].copy_from_slice(&ids);
                let before = space.rank;
                space.add(256, &buckets[j]);
                relations += 1;
                plateau = if before == space.rank { plateau + 1 } else { 0 };
            }
        }
    }
    let masks = space.masks();
    println!(
        "p={p} roots={} trials={trials} relations={relations} nullity={} traces={masks:?}",
        points.len(),
        n - space.rank
    );
    masks
}
