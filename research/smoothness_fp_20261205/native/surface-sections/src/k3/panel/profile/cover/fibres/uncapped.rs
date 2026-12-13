//! Remove the cap on full-rank fixtures, retaining #7842 as the lower shells.
use super::*;
mod coset;
mod kernel;
pub(in crate::k3::panel) mod dictionary;
pub(in crate::k3::panel) mod unrestricted;
pub(in crate::k3::panel) mod three;
mod length;
use kernel::*;
use std::io::Read;

fn parse(chunk: &[u8]) -> Pt {
    let get = |i| u16::from_le_bytes([chunk[i], chunk[i + 1]]) as u64;
    if get(2) == 65535 {
        INF
    } else {
        Pt {
            x: get(2),
            y: get(4),
            inf: false,
        }
    }
}

fn evaluate_label(c: Curve, basis: [Pt; 10], v: &Label) -> Pt {
    integral(v)
        .iter()
        .zip(basis)
        .fold(INF, |q, (&k, p)| c.add(q, c.mul(i64::from(k), p)))
}

mod check;
mod sections;
struct Choice {
    v: Label,
    word: length::Word,
}
struct Item {
    q: Pt,
    h: i32,
    ties: Vec<Label>,
    best: Choice,
    pure: Option<Choice>,
}
impl Item {
    fn choose(
        q: Pt,
        a: coset::Answer,
        table: &mut length::Table,
        pairs: &mut check::Pairs,
    ) -> Self {
        let mut choices = a
            .labels
            .iter()
            .map(|&v| {
                let word = table.shortest(v);
                (word.len(), v, word)
            })
            .collect::<Vec<_>>();
        choices.sort_unstable();
        let get = |(_, v, w): &(usize, Label, length::Word)| Choice {
            v: *v,
            word: w.clone(),
        };
        let best = get(&choices[0]);
        let pure = choices.iter().find(|r| r.1[9] == 0).map(get);
        for &v in &a.labels {
            let l = if v[9] == 0 {
                pure.as_ref().unwrap().word.len()
            } else {
                best.word.len().saturating_sub(v[9].unsigned_abs() as usize)
            };
            pairs.lower(v, l);
        }
        Self {
            q,
            h: a.h.try_into().unwrap(),
            ties: a.labels,
            best,
            pure,
        }
    }
    fn record(&self, s: u64, out: &mut String) {
        let pure = self
            .pure
            .as_ref()
            .map(|p| format!("{}\t{}\t{}", p.word.len(), list(&p.v), list(&p.word)))
            .unwrap_or_else(|| "-1\t-\t-".to_string());
        writeln!(
            out,
            "{s}\t{}\t{}\t{}\t{}\t{}\t{}\t{pure}",
            coords(self.q),
            self.h,
            self.ties.len(),
            self.best.word.len(),
            list(&self.best.v),
            list(&self.best.word)
        )
        .unwrap();
    }
}
fn parse_list(s: &str) -> Vec<usize> {
    s.split(',').map(|a| a.parse().unwrap()).collect()
}
fn last(hist: &[usize]) -> usize {
    hist.iter().rposition(|&k| k > 0).unwrap()
}
fn add(hist: &mut Vec<usize>, i: usize, n: usize) {
    if hist.len() <= i {
        hist.resize(i + 1, 0)
    }
    hist[i] += n;
}
fn merge(dst: &mut Vec<usize>, src: &[usize]) {
    for (i, &n) in src.iter().enumerate() {
        add(dst, i, n)
    }
}
fn digit(i: usize) -> char {
    char::from_digit(i.try_into().unwrap(), 36).unwrap()
}

pub(in crate::k3::panel) fn run(
    id: usize,
    m: &Model,
    rank: usize,
    d: i128,
    old: &str,
    folder: &str,
) {
    let g = Geometry::new(m);
    let e = Extra::new(m, &g, id);
    let extra = e.as_ref();
    let lat = Lattice::certify(rank, d, extra);
    assert!(lat.outside.is_none());
    assert_eq!(rank, 9 + usize::from(extra.is_some()));
    let gram = gram(&lat, rank);
    let plan = evaluate::Plan::new(&g, extra, &[], &[]);
    let records = std::fs::read_to_string(format!("{old}/fibres-{id}.tsv")).unwrap();
    let previous = std::fs::read_to_string(format!("{old}/labels-{id}.tsv")).unwrap();
    let labels = previous
        .lines()
        .skip(1)
        .map(|s| {
            let v = s.split('\t').nth(2).unwrap();
            v.split(',')
                .map(|a| a.parse().unwrap())
                .collect::<Vec<i32>>()
                .try_into()
                .unwrap()
        })
        .collect::<Vec<Label>>();
    let mut input =
        std::io::BufReader::new(std::fs::File::open(format!("{old}/points-{id}.bin")).unwrap());
    let mut table = length::Table::new(&lat, id, old);
    let mut pairs = check::Pairs::new(&lat);
    let mut targets = vec![];
    let mut requests = vec![];
    let mut data =
        String::from("s\tx\ty\theight\tties\tlength\tlabel\tword\tpure\tpure_label\tpure_word\n");
    let mut rows = String::from(
        "s\tkind\torder\timage\tcover\textremal\theights\tlengths\tpure\timpossible\n",
    );
    let mut extrema = String::from("s\tx\ty\theight\tlength\n");
    let mut codes = String::new();
    let mut totals = [vec![], vec![], vec![]];
    let mut covers = BTreeMap::new();
    let (mut impossible, mut excluded, mut max_points, mut missing) = (0, 0, 0, 0);
    let (mut setup, mut nodes, mut ties, mut orbits) = (0usize, 0usize, 0usize, 0usize);
    let mut first = None;
    for (s, line) in records.lines().skip(1).enumerate() {
        let s = s as u64;
        let row = line.split('\t').collect::<Vec<_>>();
        assert_eq!(s, row[0].parse::<u64>().unwrap());
        let c = evaluate::curve(&g, s);
        assert_eq!(row[1] == "singular", c.is_singular());
        if s > 0 && s.is_multiple_of(32) {
            codes.push('\n')
        }
        if c.is_singular() {
            codes += "-----";
            writeln!(rows, "{s}\tsingular\t-\t-\t-\t-\t-\t-\t-\t-").unwrap();
            continue;
        }
        let number = |i: usize| row[i].parse::<usize>().unwrap();
        let (order, image) = (number(2), number(3));
        let mut bytes = vec![0; 16 * order];
        input.read_exact(&mut bytes).unwrap();
        let mut heights = parse_list(row[6]);
        let mut lengths = parse_list(row[7]);
        let mut pure = parse_list(row[8]);
        let mut never = pure.pop().unwrap();
        let mut items = vec![];
        if number(4) > 0 {
            let (pts, branch) = evaluate::basis(&g, extra, c, s);
            assert_eq!(branch, row[1] == "branch");
            let k = kernel::build(rank, pts, &plan, c, &gram);
            setup += k.ops;
            assert_eq!(k.size, image);
            let form = coset::Form::new(&k.basis, rank, &gram, k.size);
            let mut count = 0;
            for chunk in bytes.as_chunks::<16>().0 {
                if chunk[6] != 254 {
                    continue;
                }
                let q = parse(chunk);
                if q.y > c.f.p / 2 {
                    continue;
                }
                let n = if q.y == 0 { 1 } else { 2 };
                count += n;
                let a = coset::solve(&form, &k.basis, &k.lifts[index(q, c.f.p)], &gram);
                assert!(a.h > 18);
                ties += a.labels.len();
                orbits += 1;
                nodes += a.nodes;
                for v in &a.labels {
                    assert_eq!(lat.height(v) as i64, a.h);
                    assert_eq!(evaluate_label(c, pts, v), q);
                }
                let item = Item::choose(q, a, &mut table, &mut pairs);
                add(&mut heights, item.h as usize / 2, n);
                add(&mut lengths, item.best.word.len(), n);
                if let Some(p) = &item.pure {
                    add(&mut pure, p.word.len(), n)
                } else {
                    never += n
                }
                item.record(s, &mut data);
                if item.best.word.len() > 4 {
                    first.get_or_insert((s, q, item.h));
                }
                items.push(item);
            }
            assert_eq!(count, number(4));
            missing += count;
        }
        assert_eq!(heights.iter().sum::<usize>(), image);
        assert_eq!(lengths.iter().sum::<usize>(), image);
        assert_eq!(pure.iter().sum::<usize>() + never, image);
        assert_eq!(image + number(5), order);
        impossible += never;
        excluded += number(5);
        for (dst, hist) in totals.iter_mut().zip([&heights, &lengths, &pure]) {
            merge(dst, hist)
        }
        let r = last(&heights);
        let cap = 2 * r;
        let mut edge = 0;
        if items.is_empty() {
            for record in bytes.as_chunks::<16>().0 {
                if record[6] as usize != cap {
                    continue;
                }
                let q = parse(record);
                edge += 1;
                writeln!(extrema, "{s}\t{}\t{cap}\t{}", coords(q), record[7]).unwrap();
                if (row[1] == "branch" || s == c.f.p) && q.y <= c.f.p / 2 {
                    let j = i32::from_le_bytes(record[8..12].try_into().unwrap());
                    let v = labels[j.unsigned_abs() as usize - 1].map(|x| x * j.signum());
                    assert_eq!(lat.height(&v), cap as i32);
                    requests.push(sections::Request {
                        s,
                        q,
                        h: cap as i32,
                        v,
                        length: record[7] as usize,
                        extremal: true,
                    });
                }
            }
        } else {
            for item in &items {
                let q = item.q;
                let extremal = item.h as usize == cap;
                let l = item.best.word.len();
                if extremal {
                    for t in [q, c.neg(q)].into_iter().take(if q.y == 0 { 1 } else { 2 }) {
                        writeln!(extrema, "{s}\t{}\t{cap}\t{l}", coords(t)).unwrap();
                        edge += 1;
                    }
                }
                if extremal || l > 4 {
                    requests.push(sections::Request {
                        s,
                        q,
                        h: item.h,
                        v: item.best.v,
                        length: l,
                        extremal,
                    });
                }
            }
            targets.push((s, items));
        }
        assert_eq!(edge, heights[r]);
        max_points += edge;
        *covers.entry(cap).or_insert(0) += 1;
        for x in [
            r,
            last(&lengths),
            last(&pure),
            usize::from(never > 0),
            order / image + 10 * usize::from(row[1] == "branch"),
        ] {
            codes.push(digit(x))
        }
        writeln!(
            rows,
            "{s}\t{}\t{order}\t{image}\t{cap}\t{edge}\t{}\t{}\t{}\t{never}",
            row[1],
            list(&heights),
            list(&lengths),
            list(&pure)
        )
        .unwrap();
    }
    assert_eq!(records.lines().count(), g.short.f.p as usize + 2);
    assert_eq!(input.read(&mut [0]).unwrap(), 0);
    codes.push('\n');
    println!(
        "COVER {id} frequencies={covers:?} extrema={max_points} new={missing} excluded={excluded}"
    );
    println!(
        "LENGTH {id} augmented={} pure={} impossible={impossible} first={first:?}",
        list(&totals[1]),
        list(&totals[2])
    );
    println!("MINIMUM {id} heights={}", list(&totals[0]));
    println!("COST {id} fibres={} setup_add={setup} orbits={orbits} nodes={nodes} ties={ties} word_probes={} audit_probes={} patch_bytes={}",targets.len(),table.probes,pairs.probes,data.len());
    for (file, content) in [("new", data), ("fibres", rows), ("extrema", extrema)] {
        std::fs::write(format!("{folder}/{file}-{id}.tsv"), content).unwrap();
    }
    std::fs::write(format!("{folder}/codes-{id}.txt"), codes).unwrap();
    check::ambient(id, &g, extra, &lat, &targets, 18);
    sections::emit(&g, extra, id, folder, &requests);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn radius_44_with_four_ties() {
        let model = Model::new(FIXTURES.lines().nth(3).unwrap());
        let g = Geometry::new(&model);
        let lat = Lattice::certify(9, 18432, None);
        let mat = gram(&lat, 9);
        let plan = evaluate::Plan::new(&g, None, &[], &[]);
        let c = evaluate::curve(&g, 710);
        let (pts, _) = evaluate::basis(&g, None, c, 710);
        let k = kernel::build(9, pts, &plan, c, &mat);
        let form = coset::Form::new(&k.basis, 9, &mat, k.size);
        let q = Pt {
            inf: false,
            x: 208,
            y: 3519,
        };
        let solution = coset::solve(&form, &k.basis, &k.lifts[index(q, c.f.p)], &mat);
        assert_eq!((solution.h, solution.labels.len()), (44, 4));
        for v in solution.labels {
            assert_eq!(label_at(&g, None, &v, 710), q);
            assert_eq!(lat.height(&v), 44);
        }
    }

    #[test]
    fn target_translation_preserves_ties() {
        let lat = Lattice::certify(9, 18432, None);
        let mat = gram(&lat, 9);
        let mut b =
            std::array::from_fn(|i| std::array::from_fn(|j| if i == j && i < 9 { 2 } else { 0 }));
        reduce(&mut b, 9, &mat);
        let form = coset::Form::new(&b, 9, &mat, 512);
        let mut v = [0; 10];
        v[0] = 1;
        let a = coset::solve(&form, &b, &v, &mat);
        v[1] += 26;
        let shifted = coset::solve(&form, &b, &v, &mat);
        assert_eq!(a.h, 4);
        assert!(a.labels.contains(&[3, 0, 0, 0, 0, 0, 0, 0, 0, 0]));
        assert!(a.labels.contains(&[-3, 0, 0, 0, 0, 0, 0, 0, 0, 0]));
        assert_eq!(a.labels, shifted.labels);
    }
}
