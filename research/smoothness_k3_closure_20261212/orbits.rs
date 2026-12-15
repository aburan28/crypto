//! Analyze the sorted stream independently of the breadth-first traversal.
//! The parent checker already proves the incidence symmetry on the inputs.
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{read, read_to_string, write};
use std::io::Write;
type State = [u16; 34];
type Label = [i32; 10];

fn read_states(bytes: &[u8]) -> Vec<State> {
    let mut chunks = bytes.chunks_exact(68);
    let mut states = Vec::new();
    for chunk in &mut chunks {
        let st: State =
            std::array::from_fn(|i| u16::from_le_bytes([chunk[2 * i], chunk[2 * i + 1]]));
        assert!(st[0] >= 15504 && st[33] < 31792 && st.windows(2).all(|p| p[0] < p[1]));
        assert!(states.last().is_none_or(|p| p < &st));
        states.push(st);
    }
    assert!(chunks.remainder().is_empty());
    states
}
fn main() {
    let mut labels = BTreeMap::new();
    for line in read_to_string("top/pool-4.tsv").unwrap().lines().skip(1) {
        let (id, label) = line.split_once('\t').unwrap();
        let v: Label = label
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert!(labels.insert(v, id.parse::<u16>().unwrap()).is_none());
    }
    let mut image = vec![0; 31792];
    for (&v, &j) in &labels {
        let mut w = v;
        for (i, k) in [2, -1, -1, -1, -1, -1, -1, -1, 2, 0]
            .into_iter()
            .enumerate()
        {
            w[i] -= v[8] * k;
        }
        let u = labels
            .get(&w)
            .or_else(|| labels.get(&w.map(|k| -k)))
            .unwrap();
        assert_eq!(j == *u, v[8] == 0);
        image[j as usize] = *u;
    }
    let states = read_states(&read("closed.bin").unwrap());
    let mut counts = BTreeMap::new();
    let mut frequency = BTreeMap::new();
    for st in &states {
        let mut other = st.map(|x| image[x as usize]);
        other.sort_unstable();
        assert!(states.binary_search(&other).is_ok());
        assert_ne!(other, *st);
        let n = st.iter().filter(|&&x| image[x as usize] != x).count();
        let changes = st
            .iter()
            .filter(|x| other.binary_search(x).is_err())
            .count();
        *counts.entry((n, changes)).or_insert(0usize) += 1;
        for &x in st {
            *frequency.entry(x).or_insert(0usize) += 1;
        }
    }
    let mut t = std::fs::File::create("frequency.tsv").unwrap();
    writeln!(t, "class\timage\tvertices").unwrap();
    for (&j, &f) in &frequency {
        let x = image[j as usize];
        assert_eq!(frequency[&x], f);
        writeln!(t, "{j}\t{x}\t{f}").unwrap();
    }
    let common = frequency
        .iter()
        .filter_map(|(&j, &f)| (f == states.len()).then_some(j))
        .collect::<BTreeSet<_>>();
    let mut tally = String::from("nonzero\tchanges\tvertices\torbits\n");
    for ((n, d), c) in counts {
        assert_eq!(c % 2, 0);
        tally += &format!("{n}\t{d}\t{c}\t{}\n", c / 2);
    }
    write("orbits.tsv", tally).unwrap();
    println!(
        "REFLECTION vertices={} orbits={} fixed=0 classes={} common={common:?}",
        states.len(),
        states.len() / 2,
        frequency.len()
    );
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    #[should_panic]
    fn truncated() {
        read_states(&[0; 67]);
    }
    #[test]
    #[should_panic]
    fn duplicate() {
        let record = (15504u16..15538)
            .flat_map(u16::to_le_bytes)
            .collect::<Vec<_>>();
        assert_eq!(read_states(&record).len(), 1);
        read_states(&record.repeat(2));
    }
}
