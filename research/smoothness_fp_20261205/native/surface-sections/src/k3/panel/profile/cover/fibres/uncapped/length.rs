//! Exact word length using all sums of at most three atoms.
use super::*;
pub struct Table {
    atoms: Vec<Label>,
    small: HashMap<Label, [u16; 3]>,
    pub probes: usize,
}
pub type Word = Vec<i32>;
impl Table {
    pub fn new(lat: &Lattice, id: usize, old: &str) -> Self {
        let mut atoms = lat.through(4);
        atoms.sort_unstable();
        atoms.retain(|v| *v != [0; 10]);
        let file = std::fs::read_to_string(format!("{old}/atoms-{id}.tsv")).unwrap();
        assert_eq!(
            file,
            atoms.iter().map(|v| list(v) + "\n").collect::<String>()
        );
        assert!(atoms.iter().all(|v| v[9] == 0));
        let mut small = HashMap::new();
        let mut padded = vec![[0; 10]];
        padded.extend(&atoms);
        for (i, a) in padded.iter().enumerate() {
            for (j, b) in padded[..=i].iter().enumerate() {
                let v = plus(a, b);
                for (k, c) in padded[..=j].iter().enumerate() {
                    // Zeros at the front of the sorted triple minimize length.
                    let w = [k as u16, j as u16, i as u16];
                    let slot = small.entry(plus(&v, c)).or_insert(w);
                    *slot = (*slot).min(w);
                }
            }
        }
        println!("TABLE {id} atoms={} sums={}", atoms.len(), small.len());
        Self {
            atoms,
            small,
            probes: 0,
        }
    }
    fn search(&mut self, v: Label, depth: usize, start: usize) -> Option<Word> {
        if depth == 0 {
            self.probes += 1;
            return self.small.get(&v).map(|w| {
                w.iter()
                    .copied()
                    .filter(|&i| i > 0)
                    .map(i32::from)
                    .collect()
            });
        }
        for i in start..self.atoms.len() {
            let a = self.atoms[i];
            let z = std::array::from_fn(|j| v[j] - a[j]);
            if let Some(mut w) = self.search(z, depth - 1, i) {
                w.push(i as i32 + 1);
                return Some(w);
            }
        }
        None
    }
    pub fn shortest(&mut self, v: Label) -> Word {
        let mut u = v;
        u[9] = 0;
        let mut w = (0..).find_map(|d| self.search(u, d, 0)).unwrap();
        w.extend(std::iter::repeat_n(
            1000 * v[9].signum(),
            v[9].unsigned_abs() as usize,
        ));
        let mut sum = [0; 10];
        for &j in &w {
            if j.abs() == 1000 {
                sum[9] += j.signum()
            } else {
                sum = plus(&sum, &self.atoms[j as usize - 1])
            }
        }
        assert_eq!(sum, v);
        w
    }
}
