//! Exchange graph on the verified winner list, ignoring order and signs.
use std::collections::{BTreeSet, VecDeque};
type Set = BTreeSet<usize>;
fn indices(s: &str) -> Set {
    if s == "-" {
        return Set::new();
    }
    s.split(',').map(|x| x.parse().unwrap()).collect()
}
fn components(rows: &[Set], threshold: usize) -> Vec<Vec<usize>> {
    let mut unseen = (0..rows.len()).collect::<Set>();
    let mut result = vec![];
    while let Some(root) = unseen.pop_first() {
        let mut queue = VecDeque::from([root]);
        let mut out = vec![];
        while let Some(i) = queue.pop_front() {
            out.push(i);
            unseen.retain(|&j| {
                if rows[i].difference(&rows[j]).count() <= threshold {
                    queue.push_back(j);
                    false
                } else {
                    true
                }
            });
        }
        out.sort_unstable();
        result.push(out)
    }
    result.sort_by_key(|c| std::cmp::Reverse(c.len()));
    result
}
fn main() {
    let text = std::fs::read_to_string("records/winners.tsv").unwrap();
    let table = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let rows = table.iter().map(|r| indices(r[0])).collect::<Vec<_>>();
    assert!(rows.iter().all(|r| r.len() == 5));
    for limit in 1..=5 {
        let blocks = components(&rows, limit);
        let mut sizes = std::collections::BTreeMap::new();
        for c in &blocks {
            *sizes.entry(c.len()).or_insert(0usize) += 1
        }
        println!("EXCHANGE limit={limit} sizes={sizes:?}");
        if blocks.len() == 1 {
            break;
        }
        if blocks.len() > 10 {
            continue;
        }
        for c in blocks {
            let common = |field: usize| {
                c.iter()
                    .map(|&i| indices(table[i][field]))
                    .reduce(|x, y| x.intersection(&y).copied().collect())
                    .unwrap()
            };
            let range = c
                .iter()
                .map(|&i| table[i][1].parse::<usize>().unwrap())
                .collect::<Set>();
            let pool = c
                .iter()
                .flat_map(|&i| rows[i].iter().copied())
                .collect::<Set>();
            println!("BLOCK first={} size={} pool={} scores={range:?} shared={:?} mixed={:?} repeat={:?}",c[0],c.len(),pool.len(),common(0),common(3),common(4));
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn bridge() {
        let v = ["1,2", "2,3", "3,4", "5,6"].map(indices);
        assert_eq!(components(&v, 1), vec![vec![0, 1, 2], vec![3]]);
        assert_eq!(components(&v, 2).len(), 1);
    }
}
