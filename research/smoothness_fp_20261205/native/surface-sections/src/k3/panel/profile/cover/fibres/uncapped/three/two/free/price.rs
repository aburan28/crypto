use super::*;
use split::pack;

pub(super) struct Index {
    cheap: Vec<(i64, i32, u8)>,
    triples: Vec<(i64, i32, u8)>,
    lookup: HashMap<i64, (i32, u8)>,
    cache: HashMap<i64, Rates>,
    pub probes: [usize; 3],
}
#[derive(Clone, Copy)]
pub(super) struct Rates {
    pub one: u8,
    pub ways: [Pair; 8],
}
impl Rates {
    pub fn new() -> Self {
        Self {
            one: NEVER,
            ways: [NONE; 8],
        }
    }
    pub fn take(&mut self, rhs: Self, negative: bool) {
        self.one = self.one.min(rhs.one);
        for (old, mut q) in self.ways.iter_mut().zip(rhs.ways) {
            if q.cap < old.cap {
                if negative {
                    q.word = q.word.map(flip);
                }
                *old = q;
            }
        }
    }
}
impl Index {
    pub fn new(a: &[Letter]) -> Self {
        let n = a.partition_point(|x| x.id.abs() < 10000);
        let mut cheap = a
            .iter()
            .map(|x| (pack(&x.v), x.id, x.cap as u8))
            .collect::<Vec<_>>();
        let triples = cheap.split_off(n);
        for row in [&cheap, &triples] {
            assert!(row.windows(2).all(|w| w[0].2 <= w[1].2));
        }
        let lookup = triples
            .iter()
            .map(|&(k, i, h)| (k, (i, h)))
            .collect::<HashMap<_, _>>();
        assert_eq!(lookup.len(), triples.len());
        Self {
            cheap,
            triples,
            lookup,
            cache: HashMap::new(),
            probes: [0; 3],
        }
    }
    pub fn count(&self) -> usize {
        self.cache.len()
    }
    pub fn add(&mut self, v: &Label, answer: &mut Rates) {
        let k = pack(v);
        let z = k.abs();
        let r = self.cache.entry(z).or_insert_with(|| {
            let mut r = Rates::new();
            let first = self.triples[0].2;
            for &(x, i, p) in &self.cheap {
                if r.ways[0].cap == first {
                    break;
                }
                self.probes[usize::from(p > 0)] += 1;
                if let Some(&(j, t)) = self.lookup.get(&(z - x)) {
                    let u = &mut r.ways[P.binary_search(&p).unwrap()];
                    if t < u.cap {
                        *u = Pair {
                            cap: t,
                            word: [i, j],
                        };
                    }
                }
            }
            r.one = r.ways[0].cap;
            // A double can only improve the pair-free cost while each
            // component is strictly cheaper than the current solution.
            for &(x, i, t) in &self.triples {
                if t >= r.ways[0].cap {
                    break;
                }
                self.probes[2] += 1;
                if let Some(&(j, h)) = self.lookup.get(&(z - x)) {
                    if h < r.ways[0].cap {
                        r.ways[0] = Pair {
                            cap: t.max(h),
                            word: [i, j],
                        };
                    }
                }
            }
            r
        });
        answer.take(*r, k < 0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn opposite_slots_and_free_identity() {
        let mut r = Rates::new();
        r.ways[0] = Pair {
            cap: 14,
            word: [1, -10000],
        };
        r.ways[2] = Pair {
            cap: 12,
            word: [1001, 10001],
        };
        let mut z = Rates::new();
        z.take(r, true);
        assert_eq!(z.ways[0].word, [272, 10000]);
        assert_eq!(z.ways[2].word, [-1001, -10001]);
        assert_eq!([0, 1000].map(flip), [0, -1000]);
    }
}
