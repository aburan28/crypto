//! Fixed three-summand recognizer and short witness format.
use super::*;

#[derive(Clone, Copy)]
pub(super) struct Need {
    pub(super) length: usize,
    pub(super) extra: usize,
    pub(super) pure: i32,
}
pub(super) fn check(
    fibre: &Fibre,
    lat: &Lattice,
    atoms: &[Label],
    targets: &[Pt],
    answers: &Minima,
    need: &HashMap<Pt, Need>,
    enriched: bool,
) {
    let mut pieces = vec![[0; 10]];
    pieces.extend_from_slice(atoms);
    if enriched {
        assert!(lat.h > 4);
        for s in [-1, 1] {
            let mut v = [0; 10];
            v[9] = s;
            pieces.push(v);
        }
    }
    let mut ops = 0;
    let mut points = vec![INF];
    points.extend(pieces[1..].iter().map(|v| fibre.eval(v, &mut ops)));
    let mut buckets = HashMap::<Pt, Vec<(u16, u16)>>::new();
    for (j, &q) in points.iter().enumerate() {
        for (k, &r) in points[j..].iter().enumerate() {
            buckets
                .entry(fibre.curve.add(q, r))
                .or_default()
                .push((j as u16, (k + j) as u16));
        }
    }
    let (mut visits, mut heights, mut missed) = (0usize, 0usize, 0usize);
    for &q in targets {
        let mut best = (i32::MAX, usize::MAX);
        let mut extra = usize::MAX;
        for (i, &p) in points.iter().enumerate() {
            let t = fibre.curve.add(q, fibre.curve.neg(p));
            if let Some(matches) = buckets.get(&t) {
                visits += matches.len();
                for &(j, k) in matches {
                    let (j, k) = (j as usize, k as usize);
                    if j < i {
                        continue;
                    }
                    heights += 1;
                    let label = plus(&pieces[i], &plus(&pieces[j], &pieces[k]));
                    let h = lat.height(&label);
                    let length = usize::from(i > 0) + usize::from(j > 0) + usize::from(k > 0);
                    let used = [i, j, k].into_iter().filter(|&v| v > atoms.len()).count();
                    if h < best.0 {
                        extra = used
                    } else if h == best.0 {
                        extra = extra.min(used)
                    }
                    best = best.min((h, length));
                }
            }
        }
        let optimum = answers[&q].0;
        let expected = need[&q];
        if enriched || lat.h <= 4 {
            assert_eq!(best, (optimum, expected.length));
            assert_eq!(extra, expected.extra);
        } else if expected.pure < 0 {
            assert!(best.0 > optimum);
            missed += 1;
        } else {
            assert_eq!(best, (optimum, expected.pure as usize));
        }
    }
    let n = pieces.len();
    assert_eq!(heights, n * (n + 1) * (n + 2) / 6);
    let pairs = n * (n + 1) / 2;
    println!("JOIN enriched={enriched} pieces={n} setup_add={} pairs={pairs} keys={} query_add_and_probes={} bucket_visits={visits} heights={heights} missed={missed}",ops+pairs,buckets.len(),n*targets.len());
}

pub(super) fn code(word: &[i32]) -> String {
    if word.is_empty() {
        return "-".to_string();
    }
    let mut result = String::new();
    for &a in word {
        let value = if a < 0 {
            assert_eq!(a, -1000);
            1001
        } else {
            a as u32
        };
        for digit in [value / 36, value % 36] {
            result.push(char::from_digit(digit, 36).unwrap());
        }
    }
    result
}

pub(super) fn readback(
    path: &str,
    fibre: &Fibre,
    lat: &Lattice,
    atoms: &[Label],
    answers: &Minima,
) {
    let mut seen = HashSet::new();
    let f = fibre.curve.f;
    let mut ops = 0;
    for line in std::fs::read_to_string(path).unwrap().lines().skip(1) {
        let row = line.split('\t').collect::<Vec<_>>();
        let q = if row[0] == "O" {
            INF
        } else {
            let x = row[0].parse().unwrap();
            let y = f.sqrt(fibre.curve.rhs(x)).unwrap();
            Pt {
                inf: false,
                x,
                y: y.min(f.neg(y)),
            }
        };
        let mut v = [0; 10];
        if row[2] != "-" {
            assert_eq!(row[2].len() % 2, 0);
            for bytes in row[2].as_bytes().as_chunks::<2>().0 {
                let i = usize::from_str_radix(std::str::from_utf8(bytes).unwrap(), 36).unwrap();
                match i {
                    1000 => v[9] += 1,
                    1001 => v[9] -= 1,
                    _ => v = plus(&v, &atoms[i - 1]),
                }
            }
        }
        for (point, label) in [(q, v), (fibre.curve.neg(q), v.map(|c| -c))]
            .into_iter()
            .take(if q.inf { 1 } else { 2 })
        {
            assert!(seen.insert(point));
            let (h, choices) = &answers[&point];
            assert_eq!(h.to_string(), row[1]);
            assert_eq!(lat.height(&label), *h);
            assert!(choices.contains(&label));
            assert_eq!(fibre.eval(&label, &mut ops), point);
        }
    }
    assert_eq!(seen.len(), answers.len());
    println!(
        "COMPACT records={} expanded={} verification_add={ops}",
        seen.len().div_ceil(2),
        seen.len()
    );
}
