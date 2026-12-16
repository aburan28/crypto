//! Reconstruct the short shells from original words and verify every
//! claimed upper bound before excluding cheaper alternatives on all ties.
use super::*;
fn u(r: &[u8], i: usize) -> usize {
    u16::from_le_bytes([r[i], r[i + 1]]) as usize
}
struct Low {
    v: V,
    h: u8,
    w: Vec<usize>,
}
type Poly = [Vec<i32>; 3];
fn catalog(dir: &str, id: usize, a: &Letters) -> HashMap<i32, Poly> {
    let mut map = HashMap::new();
    for line in tsv(dir, "catalog", id).lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let j = r[0].parse::<i32>().unwrap();
        assert!(j > 0);
        let (v, h) = a[&j];
        assert_eq!(label(r[4]), v);
        assert_eq!(r[1], h.to_string());
        assert_eq!(r[2], height(v).to_string());
        let parts = nums(r[3]);
        if h > 0 {
            assert_eq!(parts.len(), 2);
            assert_eq!(add(a[&parts[0]].0, a[&parts[1]].0), v);
            assert_eq!(kind(parts[0]) + kind(parts[1]), kind(j));
        }
        assert!(map
            .insert(j, std::array::from_fn(|i| nums(r[5 + i])))
            .is_none());
    }
    map
}
pub(super) fn verify(dir: &str, id: usize, a: &Letters, bounds: &mut Bounds) {
    let prev = format!("{dir}/triples/two");
    let pairs = a
        .iter()
        .filter(|(j, _)| kind(**j) < 3)
        .map(|(&j, &x)| (j, x))
        .collect();
    let model = Model::new(&prev, id, &pairs);
    let text = tsv(&format!("{prev}/uncapped/base"), "labels", id);
    let low = text
        .lines()
        .skip(2)
        .map(|l| {
            let r = l.split('\t').collect::<Vec<_>>();
            let v = label(r[2]);
            let w = nums(r[5]);
            assert_eq!(v, w.iter().fold([0; 10], |s, i| add(s, a[i].0)));
            let h = height(v);
            assert_eq!(r[1], h.to_string());
            Low {
                v,
                h,
                w: w.into_iter()
                    .map(|i| if i == -1000 { 1001 } else { i as usize })
                    .collect(),
            }
        })
        .collect::<Vec<_>>();
    assert!(low.windows(2).all(|w| w[0].h <= w[1].h));
    assert_eq!(
        low.iter().map(|e| pos(e.v)).collect::<HashSet<_>>().len(),
        low.len()
    );
    let hi = std::fs::read(format!("{prev}/upper-{id}.bin")).unwrap();
    let bin = std::fs::read(format!("{prev}/lookup-{id}.bin")).unwrap();
    assert_eq!(hi.len() % 10 + bin.len() % 16, 0);
    let mut high = hi.as_chunks::<10>().0.iter();
    let raw = std::fs::read(format!("{dir}/front-{id}.bin")).unwrap();
    let mut data = raw.as_slice();
    let polys = catalog(dir, id, a);
    let mut values = vec![(usize::MAX, O); *polys.keys().max().unwrap() as usize + 1];
    let mut hits = vec![vec![]; model.f.p as usize];
    let mut dist = Rates::new();
    let (mut words, mut count, mut evals) = (0, 0, 0);
    for group in bin.as_chunks::<16>().0.chunk_by(|a, b| u(a, 0) == u(b, 0)) {
        let s = u(&group[0], 0);
        let fibre = model.fibre(s as i64);
        let coef = model
            .f
            .coefficient(&(0..=272).map(|i| fibre.word(&[i])).collect::<Vec<_>>());
        let mut want = vec![0u8; hits.len()];
        let mut top = 0;
        for row in group {
            let x = u(row, 2);
            assert_eq!(want[x], 0);
            hits[x].clear();
            want[x] = row[6];
            if row[6] <= 18 {
                top = top.max(row[6]);
            }
        }
        for e in low.iter().take_while(|e| e.h <= top) {
            let (x, y) = fibre.word(&e.w);
            if x < 0 || want[x as usize] != e.h {
                continue;
            }
            let hit = &mut hits[x as usize];
            if y <= model.f.p / 2 {
                hit.push(e.v);
            }
            if y == 0 || y > model.f.p / 2 {
                hit.push(inv(e.v));
            }
        }
        let mut costs = vec![];
        for b in group {
            let x = u(b, 2);
            let q = (x as i64, u(b, 4) as i64);
            let ties = &mut hits[x];
            if b[6] > 18 {
                for _ in 0..u(b, 10) {
                    let v = high.next().unwrap().map(|k| i32::from(k as i8));
                    assert_eq!(height(v), b[6]);
                    assert_eq!(fibre.at(v), q);
                    assert!(!ties.contains(&v));
                    ties.push(v);
                }
            }
            assert_eq!(ties.len(), u(b, 10));
            assert!(!ties.is_empty());
            count += ties.len();
            let one = data[0];
            let n = data[1];
            data = &data[2..];
            costs.clear();
            for _ in 0..n {
                let w = [2, 6].map(|i| i32::from_le_bytes(data[i..i + 4].try_into().unwrap()));
                let cost = check_word(a, ties, w);
                assert_eq!(cost, (data[0], data[1]));
                let [v, z] = w.map(|j| {
                    if j == 0 {
                        return O;
                    }
                    let slot = &mut values[j.unsigned_abs() as usize];
                    if slot.0 != s {
                        let y = model.f.value(s as i64, &polys[&j.abs()]);
                        assert_eq!(y, fibre.at(a[&j.abs()].0));
                        *slot = (s, y);
                        evals += 1;
                    }
                    if j < 0 {
                        model.f.neg(slot.1)
                    } else {
                        slot.1
                    }
                });
                assert_eq!(model.f.plus(coef, v, z), q);
                words += 1;
                costs.push(cost);
                data = &data[10..];
            }
            let caps = prices(&costs, b[8]);
            bounds.require(ties, one, caps);
            *dist.entry((b[7], one, caps)).or_default() += if q.1 == 0 { 1 } else { 2 };
        }
    }
    assert!(data.is_empty() && high.next().is_none());
    let text = tsv(dir, "joint", id);
    assert_eq!(dist.len() + 1, text.lines().count());
    for (r, ((l, h, caps), n)) in text.lines().skip(1).zip(dist) {
        let mut expected = vec![l as usize, h as usize];
        expected.extend(caps.map(usize::from));
        expected.push(n);
        assert_eq!(
            r.split('\t')
                .map(|x| x.parse::<usize>().unwrap())
                .collect::<Vec<_>>(),
            expected
        );
    }
    println!(
        "CHECK id={id} ties={count} words={words} evals={evals} labels={} comparisons={}",
        bounds.needed.len(),
        bounds.prove()
    );
}
