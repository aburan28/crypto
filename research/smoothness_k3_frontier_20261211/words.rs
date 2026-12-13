//! All nonzero signed coefficient vectors of weight at most four.
//! Store one shortest old suffix for each residual.
use super::*;
pub struct Old(HashMap<V, Vec<i32>>);
impl Old {
    pub fn new(a: &[V]) -> Self {
        let mut b = HashMap::from([([0; 10], vec![])]);
        for (i, &x) in a.iter().enumerate() {
            for (j, &y) in a[..=i].iter().enumerate() {
                let xy = add(x, y);
                for (k, &z) in a[..=j].iter().enumerate() {
                    b.entry(add(xy, z))
                        .or_insert_with(|| vec![atom(i), atom(j), atom(k)]);
                }
            }
        }
        for (i, &x) in a.iter().enumerate() {
            for (j, &y) in a[..=i].iter().enumerate() {
                let key = add(x, y);
                if key != [0; 10] {
                    b.insert(key, vec![atom(i), atom(j)]);
                }
            }
        }
        for (i, &x) in a.iter().enumerate() {
            b.insert(x, vec![atom(i)]);
        }
        Self(b)
    }
    pub fn find(&self, terms: &[Term], r: &[V]) -> Option<(usize, Vec<i32>, usize)> {
        for t in terms {
            for (i, &v) in r.iter().enumerate() {
                if let Some(old) = self.0.get(&add(v, neg(t.v))) {
                    if old.len() + t.letters.len() <= 4 {
                        let mut word = t.letters.clone();
                        word.extend(old);
                        return Some((i, word, t.distinct));
                    }
                }
            }
        }
        None
    }
}
pub struct Term {
    v: V,
    letters: Vec<i32>,
    distinct: usize,
}
pub fn terms(d: &[V]) -> Vec<Term> {
    fn extend(d: &[V], i: usize, v: V, w: &mut Vec<i32>, distinct: usize, out: &mut Vec<Term>) {
        for j in i..d.len() {
            for s in [1, -1] {
                let n = w.len();
                let mut sum = v;
                for _ in n..4 {
                    sum = add(sum, d[j].map(|x| s * x));
                    w.push(s * (1001 + j as i32));
                    out.push(Term {
                        v: sum,
                        letters: w.clone(),
                        distinct: distinct + 1,
                    });
                    if w.len() < 4 {
                        extend(d, j + 1, sum, w, distinct + 1, out)
                    }
                }
                w.truncate(n);
            }
        }
    }
    let mut out = vec![];
    extend(d, 0, [0; 10], &mut vec![], 0, &mut out);
    out.sort_by_key(|t| (t.distinct, t.letters.len()));
    out
}
pub fn write(dir: &str, id: i32, d: &[V], a: &[V], l: &[Vec<V>]) {
    let mut data = String::from("slot\theight\tpair\tlabel\n");
    for (i, &x) in d.iter().enumerate() {
        let (u, v) = split(x, a);
        writeln!(
            data,
            "{}\t{}\t{},{}\t{}",
            1001 + i,
            h(x),
            atom(u),
            atom(v),
            csv(&x)
        )
        .unwrap()
    }
    save(dir, &format!("gens-{id}"), data);
    let mut out = String::from("s\tx\ty\theight\ttie\tword\n");
    let mut counts = [0; 5];
    let mut repeated = 0;
    let t = terms(d);
    if !d.is_empty() {
        let b = Old::new(a);
        let input = file(&format!("ties-{id}"));
        for (r, line) in l.iter().zip(input.lines().skip(1)) {
            let (tie, w, n) = b.find(&t, r).expect("miss");
            let f = line.split('\t').collect::<Vec<_>>();
            let mult = if f[2] == "0" { 1 } else { 2 };
            counts[n] += mult;
            if w.iter().filter(|x| x.abs() > 1000).count() > n {
                repeated += mult
            }
            writeln!(out, "{}\t{tie}\t{}", f[..4].join("\t"), csv(&w)).unwrap();
        }
    } else {
        assert!(l.is_empty())
    }
    println!(
        "WORDS id={id} k={} forms={} min_distinct={counts:?} repeated={repeated}",
        d.len(),
        t.len()
    );
    save(dir, &format!("lookup-{id}"), out)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn coefficients() {
        let t = terms(&[[0; 10]; 5]);
        assert_eq!(t.len(), 680);
        assert!(t.iter().any(|x| x.letters == [1001, 1001, -1003, 1005]));
    }
}
