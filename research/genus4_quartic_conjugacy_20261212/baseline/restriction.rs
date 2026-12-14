//! The square has correction h + alpha(h), not the fourth-power norm.
//! All targets use the same representative B as their source.
use crate::{
    ambient::plus,
    cross::entry,
    obstruction::{Key, System},
    points::axes,
    shear::{difference, sym},
};
use std::collections::{BTreeMap, BTreeSet};

// The first quotient generator is fixed up to sign, or gains the
// fixed third generator. In the latter case the extra (1,3) entry
// cancels the contribution of the (3,3) entry to the norm.
pub fn test_row(key: Key, t: u32) -> u8 {
    let n = key.n;
    let z = axes(n)[2];
    let a = entry(t, n, 0, 0);
    let p = key.q[1];
    if p == 1 + z {
        assert_eq!(key.q[z as usize], z);
        (a + entry(t, n, 0, 2)) % 4
    } else {
        assert!(p == 1 || (n == 3 && p == 3));
        a
    }
}

pub struct Map {
    pub boundary: BTreeSet<u32>,
    pub offset: u32,
    pub per_target: usize,
    pub fibers: BTreeMap<u32, Vec<u32>>,
}
impl Map {
    pub fn new(source: &System, target: &System, defect: u32) -> Self {
        let key = source.key;
        assert_eq!((key.d, target.key.d, target.key.n), (2, 4, key.n));
        let lhs = &source.by_defect[&defect];
        let rhs = &target.by_defect[&0];
        assert_ne!(lhs.obstruction, 0);
        assert_eq!(test_row(key, defect), 2);
        assert_eq!(plus(defect, key.alpha(defect)), 0);
        assert_eq!(target.bs.len(), 1);
        assert_eq!(rhs.reps, rhs.valid);
        let norm = |k| plus(k, key.alpha(k));
        let stab = &source.by_defect[&0].valid;
        assert_eq!(stab, &rhs.valid);
        assert!(stab.iter().all(|&k| plus(k, k) == 0));
        let boundary: BTreeSet<_> = stab.iter().copied().map(norm).collect();
        assert_eq!(boundary, source.bs);
        for &b in &boundary {
            assert_eq!(norm(b), 0);
            assert_eq!(test_row(key, b), 0);
        }
        let w = boundary.len();
        let per_target = stab.len() / (w * w);
        assert_eq!(per_target * w * w, stab.len());
        let offset = boundary
            .iter()
            .map(|&b| plus(norm(lhs.reps[0]), b))
            .min()
            .unwrap();
        let mut fibers = BTreeMap::<u32, Vec<u32>>::new();
        let mut expanded = BTreeSet::new();
        for &k in &lhs.reps {
            let t = norm(k);
            assert_eq!(test_row(key, t), test_row(key, defect));
            assert_eq!(sym(t, key.n), 0);
            assert_eq!(key.alpha(t), t);
            assert_eq!(target.key.norm(t), 0);
            fibers.entry(t).or_default().push(k);
            for &b in &boundary {
                let v = plus(k, b);
                assert!(v >= k && expanded.insert(v));
                assert_eq!(norm(v), t);
            }
        }
        assert_eq!(expanded, lhs.valid.iter().copied().collect());
        assert_eq!(fibers.len(), w);
        let map = Self {
            boundary,
            offset,
            per_target,
            fibers,
        };
        assert_eq!(map.offset, 2);
        assert!(!map.attained(0));
        for &t in &rhs.reps {
            assert_eq!(
                map.fibers.get(&t).map_or(0, Vec::len),
                if map.attained(t) { per_target } else { 0 }
            );
        }
        // Check transport to every other representative via changes of
        // shear coordinates. A full boundary has zero two-term norm.
        for &b in &source.bh {
            assert_eq!(norm(b), 0);
            let other = plus(defect, sym(b, key.n));
            let v = &source.by_defect[&other];
            assert_eq!(v.obstruction, lhs.obstruction);
            assert_eq!(
                map.offset,
                source
                    .bs
                    .iter()
                    .map(|&s| plus(norm(v.reps[0]), s))
                    .min()
                    .unwrap()
            );
        }
        map
    }
    // Greedy binary basis. The resulting list and the affine offset
    // specify every attainable target without the full detail table.
    pub fn basis(&self) -> String {
        let mut span = BTreeSet::from([0u32]);
        let mut basis = Vec::new();
        for &v in &self.boundary {
            if !span.contains(&v) {
                basis.push(format!("{v:08x}"));
                let extra: Vec<_> = span.iter().map(|&x| plus(x, v)).collect();
                span.extend(extra);
            }
        }
        assert_eq!(span, self.boundary);
        assert_eq!(span.len(), 1 << basis.len());
        if basis.is_empty() {
            "-".into()
        } else {
            basis.join(" ")
        }
    }
    pub fn attained(&self, t: u32) -> bool {
        self.boundary.contains(&difference(t, self.offset))
    }
    pub fn roots(&self, t: u32) -> &[u32] {
        self.fibers.get(&t).map_or(&[], Vec::as_slice)
    }
}
