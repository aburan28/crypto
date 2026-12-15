//! Exact signed sums. Nine signed radix-128 digits suffice here.
use super::*;
fn pack(v: V) -> i64 {
    assert_eq!(v[9], 0);
    assert!(v.iter().all(|x| x.abs() <= 18));
    v[..9].iter().fold(0, |z, &x| 128 * z + i64::from(x))
}
struct Model {
    old: Vec<HashSet<i64>>,
    paid: Vec<i64>,
    labels: Vec<Vec<i64>>,
    solo: Vec<Vec<u8>>,
    forms: Vec<(usize, [usize; 4])>,
}
fn forms() -> Vec<(usize, [usize; 4])> {
    let mut out = vec![];
    for mut i in 0..9usize.pow(5) {
        let mut w = [10; 4];
        let mut k = 0;
        let mut support = 0;
        for j in 0..5 {
            let x = (i % 9) as i32 - 4;
            i /= 9;
            if x == 0 {
                continue;
            }
            support += 1;
            for _ in 0..x.abs() {
                if k < 4 {
                    w[k] = 2 * j + usize::from(x < 0)
                }
                k += 1
            }
        }
        if support >= 2 && k <= 4 {
            out.push((k, w))
        }
    }
    out.sort_by_key(|f| f.0);
    out
}
impl Model {
    fn new(a: &[V], p: &[V], l: &[Vec<V>]) -> Self {
        assert!(a.iter().flatten().all(|x| x.abs() <= 3));
        assert!(p.iter().flatten().all(|x| x.abs() <= 6));
        let mut old = vec![HashSet::from([0i64])];
        let aa = a.iter().copied().map(pack).collect::<Vec<_>>();
        for n in 1..=3 {
            let mut b = old[n - 1].clone();
            for x in &aa {
                for y in &old[n - 1] {
                    b.insert(x + y);
                }
            }
            old.push(b)
        }
        let labels = l
            .iter()
            .map(|r| r.iter().copied().map(pack).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let paid = p.iter().copied().map(pack).collect::<Vec<_>>();
        let solo = paid
            .iter()
            .map(|&x| {
                labels
                    .iter()
                    .map(|r| {
                        for k in 1..=4 {
                            let z = k as i64 * x;
                            if r.iter().any(|v| {
                                old[4 - k].contains(&(v - z)) || old[4 - k].contains(&(v + z))
                            }) {
                                return k as u8;
                            }
                        }
                        0
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        Self {
            old,
            paid,
            labels,
            solo,
            forms: forms(),
        }
    }
    fn singleton(&self, d: &Key, i: usize) -> u8 {
        d.iter()
            .map(|&j| self.solo[j][i])
            .filter(|&x| x != 0)
            .min()
            .unwrap_or(0)
    }
    fn first_miss(&self, d: &Key) -> usize {
        let mut letters = [0; 11];
        for (i, &j) in d.iter().enumerate() {
            letters[2 * i] = self.paid[j];
            letters[2 * i + 1] = -self.paid[j]
        }
        let mut sums = [0; 640];
        for (z, (_, idx)) in sums.iter_mut().zip(&self.forms) {
            *z = idx.iter().map(|&i| letters[i]).sum::<i64>()
        }
        for (i, r) in self.labels.iter().enumerate() {
            if d.iter().any(|&j| self.solo[j][i] != 0) {
                continue;
            }
            if !r.iter().any(|&v| {
                sums[..40].iter().any(|&z| self.old[2].contains(&(v - z)))
                    || sums[40..200]
                        .iter()
                        .any(|&z| self.old[1].contains(&(v - z)))
                    || sums[200..].contains(&v)
            }) {
                return i;
            }
        }
        self.labels.len()
    }
}
pub fn classify(a: &[V], p: &[V], l: &[Vec<V>], keys: &[Key], dir: &str) -> Vec<(usize, Key)> {
    let m = Model::new(a, p, l);
    let lens = [2, 3, 4].map(|k| m.forms.iter().filter(|t| t.0 == k).count());
    println!(
        "MODEL forms={lens:?} old_balls={:?}",
        m.old.iter().map(HashSet::len).collect::<Vec<_>>()
    );
    assert_eq!(lens, [40, 160, 440]);
    let mut miss = vec![0; keys.len()];
    std::thread::scope(|s| {
        let n = keys.len().div_ceil(4);
        for (out, ids) in miss.chunks_mut(n).zip(keys.chunks(n)) {
            let model = &m;
            s.spawn(move || {
                for (x, key) in out.iter_mut().zip(ids) {
                    *x = model.first_miss(key)
                }
            });
        }
    });
    let weights = file("ties-4")
        .lines()
        .skip(1)
        .map(|r| {
            if r.split('\t').nth(2) == Some("0") {
                1usize
            } else {
                2
            }
        })
        .collect::<Vec<_>>();
    let mut mixed_freq = vec![0; l.len()];
    let mut use_freq = vec![0; p.len()];
    let mut hist = BTreeMap::new();
    let mut winners = vec![];
    let mut data =
        String::from("dictionary\tmixed\trepeated_only\tmixed_orbits\trepeated_orbits\n");
    let mut tested = 0;
    let mut stops = vec![0; l.len() + 1];
    for (d, i) in keys.iter().zip(miss) {
        stops[i] += 1;
        tested += (i + 1).min(l.len());
        if i < l.len() {
            continue;
        }
        for &x in d {
            use_freq[x] += 1
        }
        let mut mixed = vec![];
        let mut rep = vec![];
        for (j, n) in mixed_freq.iter_mut().enumerate() {
            match m.singleton(d, j) {
                0 => {
                    mixed.push(j);
                    *n += 1
                }
                1 => {}
                _ => rep.push(j),
            }
        }
        let score = mixed.iter().map(|&j| weights[j]).sum::<usize>();
        let rc = rep.iter().map(|&j| weights[j]).sum::<usize>();
        *hist.entry((score, rc)).or_insert(0) += 1;
        winners.push((score, *d));
        writeln!(
            data,
            "{}\t{score}\t{rc}\t{}\t{}",
            ids(d),
            ids(&mixed),
            ids(&rep)
        )
        .unwrap();
    }
    save(dir, "winners", data);
    let mut summary = String::from("orbit\tfirst_miss\tforced_mixed\n");
    for (i, (n, f)) in stops.iter().zip(&mixed_freq).enumerate() {
        writeln!(summary, "{i}\t{n}\t{f}").unwrap()
    }
    save(dir, "orbits", summary);
    let mut gen = String::from("index\tcount\theight\tlabel\n");
    for (i, &n) in use_freq.iter().enumerate() {
        if n != 0 {
            writeln!(gen, "{i}\t{n}\t{}\t{}", h(p[i]), csv(&p[i])).unwrap()
        }
    }
    save(dir, "generators", gen);
    let common = |v: &[usize]| {
        v.iter()
            .enumerate()
            .filter_map(|(i, &n)| (n == winners.len()).then_some(i))
            .collect::<Vec<_>>()
    };
    println!(
        "EXACT orbit_tests={tested} winners={} hist={hist:?}",
        winners.len()
    );
    println!(
        "COMMON generators={:?} mixed_orbits={:?}",
        common(&use_freq),
        common(&mixed_freq)
    );
    winners.sort();
    winners
}
