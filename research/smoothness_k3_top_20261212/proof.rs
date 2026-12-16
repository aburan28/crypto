use super::*;
type Poly = [Vec<i32>; 3];
pub(super) struct Replay {
    model: Model,
    polys: HashMap<i32, Poly>,
    cases: Vec<String>,
    keys: Vec<[usize; 6]>,
    pool: String,
    used: HashSet<i32>,
}
impl Replay {
    pub fn new(dir: &str, id: usize, a: &Letters) -> Self {
        let prev = format!("{dir}/free/triples/two");
        let pairs = a
            .iter()
            .filter(|(j, _)| kind(**j) < 3)
            .map(|(&j, &x)| (j, x))
            .collect();
        let model = Model::new(&prev, id, &pairs);
        let mut polys = HashMap::new();
        for line in tsv(dir, "catalog", id).lines().skip(1) {
            let r = line.split('\t').collect::<Vec<_>>();
            let j = r[0].parse::<i32>().unwrap();
            let (v, h) = a[&j];
            assert_eq!(label(r[4]), v);
            assert_eq!(r[1], h.to_string());
            assert_eq!(r[2], height(v).to_string());
            if h > 0 {
                let [x, y]: W = nums(r[3]).try_into().unwrap();
                assert_eq!(add(a[&x].0, a[&y].0), v);
                assert_eq!([kind(x), kind(y)], [1, 2]);
            }
            assert!(polys
                .insert(j, std::array::from_fn(|i| nums(r[5 + i])))
                .is_none());
        }
        let bin = std::fs::read(format!("{prev}/lookup-{id}.bin")).unwrap();
        assert_eq!(bin.len() % 16, 0);
        let raw = std::fs::read(format!("{dir}/free/front-{id}.bin")).unwrap();
        let mut front = raw.as_slice();
        let mut keys = vec![];
        for b in bin.as_chunks::<16>().0 {
            let n = front[1] as usize;
            let corners = front[2..2 + 10 * n].as_chunks::<10>().0;
            let ok = |t| corners.iter().any(|w| w[0] == 0 && w[1] <= t);
            assert!(ok(16));
            if !ok(14) {
                let u = |j: usize| u16::from_le_bytes([b[j], b[j + 1]]) as usize;
                keys.push([u(0), u(2), u(4), b[6] as usize, b[7] as usize, u(10)]);
            }
            front = &front[2 + 10 * n..];
        }
        assert!(front.is_empty());
        let cases = tsv(dir, "cases", id)
            .lines()
            .skip(1)
            .map(String::from)
            .collect::<Vec<_>>();
        assert_eq!(keys.len(), cases.len());
        Self {
            model,
            polys,
            cases,
            keys,
            pool: tsv(dir, "pool", id),
            used: HashSet::new(),
        }
    }
    pub fn check(
        &mut self,
        i: usize,
        line: &str,
        ties: &[V],
        words: &BTreeSet<W>,
        a: &Letters,
    ) -> usize {
        let (prefix, s) = self.cases[i].rsplit_once('\t').unwrap();
        assert_eq!(prefix, line);
        let mut it = prefix.split('\t');
        let [s0, x, y, h, l, n] = self.keys[i];
        for v in [s0, x, y, h, l] {
            assert_eq!(it.next().unwrap(), v.to_string());
        }
        assert_eq!(n, ties.len());
        let f = &self.model.f;
        let fibre = self.model.fibre(s0 as i64);
        let q = (x as i64, y as i64);
        for &v in ties {
            assert_eq!(fibre.at(v), q);
        }
        let coef = f.coefficient(&(0..=272).map(|j| fibre.word(&[j])).collect::<Vec<_>>());
        let mut cache = HashMap::new();
        let mut checks = 0;
        let mut native = s.split(';');
        for &w in words {
            assert_eq!(nums(native.next().unwrap()), w);
            let [p, r] = w.map(|j| {
                if j == 0 {
                    return O;
                }
                *cache.entry(j).or_insert_with(|| {
                    self.used.insert(j.abs());
                    let z = f.value(s0 as i64, &self.polys[&j.abs()]);
                    let p = if j < 0 { f.neg(z) } else { z };
                    assert_eq!(p, fibre.at(a[&j].0));
                    p
                })
            });
            assert_eq!(f.plus(coef, p, r), q);
            checks += 1;
            if y != 0 {
                assert_eq!(f.plus(coef, f.neg(p), f.neg(r)), f.neg(q));
                checks += 1;
            }
        }
        assert!(native.next().is_none());
        checks
    }
    pub fn finish(self, slots: &BTreeSet<usize>, a: &Letters, n: usize) {
        assert_eq!(self.used.len(), self.polys.len());
        let mut lines = self.pool.lines().skip(1);
        for &j in slots {
            let (key, v) = lines.next().unwrap().split_once('\t').unwrap();
            assert_eq!(key, j.to_string());
            assert_eq!(label(v), a[&(j as i32)].0);
        }
        assert!(lines.next().is_none());
        assert_eq!(n, self.keys.len());
    }
}
