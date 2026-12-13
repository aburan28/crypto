//! Exact additive word lengths for minimum section labels, including ties.
use super::*;

type Word = Vec<i32>;
pub(super) struct Words<'a> {
    lat: &'a Lattice,
    atoms: &'a [Label],
    small: HashMap<Label, Word>,
    probes: usize,
    branches: usize,
    tested: usize,
    checks: usize,
}
impl<'a> Words<'a> {
    pub(super) fn new(lat: &'a Lattice, atoms: &'a [Label]) -> Self {
        // The signed exceptional sections plus N,N' generate the planted
        // group, since T=N+N' supplies the missing residue class.
        assert!(atoms.len() < 1000);
        for j in 0..=9 {
            if j == 9 && lat.h != 4 {
                continue;
            }
            let mut basis = [0; 10];
            basis[j] = if j < 8 { 3 } else { 1 };
            assert!(atoms.contains(&basis));
        }
        assert!(atoms.contains(&[-2, 1, 1, 1, 1, 1, 1, 1, -1, 0]));
        for a in atoms {
            assert!(atoms.contains(&a.map(|x| -x)));
            assert!(lat.h == 4 || a[9] == 0);
        }
        let mut small = HashMap::from([([0; 10], vec![])]);
        for (i, &v) in atoms.iter().enumerate() {
            small.insert(v, vec![1 + i as i32]);
        }
        for (i, v) in atoms.iter().enumerate() {
            for (j, w) in atoms[..=i].iter().enumerate() {
                small
                    .entry(plus(v, w))
                    .or_insert_with(|| vec![1 + i as i32, 1 + j as i32]);
            }
        }
        Self {
            lat,
            atoms,
            small,
            probes: 0,
            branches: 0,
            tested: 0,
            checks: 0,
        }
    }
    fn search(&mut self, v: Label, n: i32) -> Option<Word> {
        if n == 2 {
            self.probes += 1;
            return self.small.get(&v).cloned();
        }
        for (i, a) in self.atoms.iter().enumerate() {
            self.branches += 1;
            let rest = std::array::from_fn(|j| v[j] - a[j]);
            if self.lat.height(&rest) > 4 * (n - 1).pow(2) {
                continue;
            }
            if let Some(mut w) = self.search(rest, n - 1) {
                w.push(i as i32 + 1);
                return Some(w);
            }
        }
        None
    }
    pub(super) fn shortest(&mut self, v: Label) -> (usize, Word) {
        self.tested += 1;
        let mut projected = v;
        // In fixtures with h(S)>4, every atom has j=0. Any shortest
        // word has exactly |j| copies of one sign of S.
        let j = if self.lat.h > 4 {
            projected[9] = 0;
            v[9]
        } else {
            0
        };
        let mut n = 2;
        let mut w = loop {
            if let Some(w) = self.search(projected, n) {
                break w;
            }
            n += 1;
        };
        w.extend(std::iter::repeat_n(
            1000 * j.signum(),
            j.unsigned_abs() as usize,
        ));
        let mut sum = [0; 10];
        for &i in &w {
            self.checks += 1;
            if i.abs() == 1000 {
                sum[9] += i.signum()
            } else {
                sum = plus(&sum, &self.atoms[i as usize - 1]);
            }
        }
        assert_eq!(sum, v);
        (j.unsigned_abs() as usize, w)
    }
    pub(super) fn analyze(
        &mut self,
        id: usize,
        folder: &str,
        fibre: &Fibre,
        targets: &[Pt],
        cap: i32,
        answers: &Minima,
    ) -> HashMap<Pt, Label> {
        let mut compact = String::from("x\theight\tword\n");
        let mut requirements = HashMap::new();
        let mut selected = HashMap::new();
        let mut table = String::from(
            "x\ty\theight\tties\tmin_word\tmin_extra\tmin_pure\tlabel\tword\tfrontier\n",
        );
        let mut dictionary = String::from("id\tlabel\n");
        for (i, a) in self.atoms.iter().enumerate() {
            writeln!(dictionary, "{}\t{}", i + 1, list(a)).unwrap();
        }
        let mut hist = BTreeMap::new();
        let mut pure = BTreeMap::new();
        let mut extra = BTreeMap::new();
        let mut hard = vec![];
        let mut lengths = 0;
        for &q in targets {
            let (h, labels) = &answers[&q];
            let mut choices = vec![];
            let mut best_by_extra = BTreeMap::new();
            for &v in labels {
                let (k, w) = self.shortest(v);
                let l = w.len();
                let best = best_by_extra.entry(k).or_insert(l - k);
                *best = (*best).min(l - k);
                choices.push((l, k, v, w));
            }
            let (n, _, v, w) = choices.into_iter().min().unwrap();
            lengths += n;
            let k = *best_by_extra.keys().next().unwrap();
            let p = best_by_extra.get(&0).map_or(-1, |&x| x as i32);
            *hist.entry(n).or_insert(0usize) += 1;
            *pure.entry(p).or_insert(0usize) += 1;
            *extra.entry(k).or_insert(0usize) += 1;
            requirements.insert(
                q,
                join::Need {
                    length: n,
                    extra: k,
                    pure: p,
                },
            );
            if q.inf || q.y <= fibre.curve.f.p / 2 {
                let x = if q.inf { "O".into() } else { q.x.to_string() };
                writeln!(compact, "{x}\t{h}\t{}", join::code(&w)).unwrap();
            }
            selected.insert(q, v);
            let frontier = best_by_extra
                .iter()
                .map(|(a, b)| format!("{a}+{b}"))
                .collect::<Vec<_>>()
                .join(",");
            writeln!(
                table,
                "{}\t{h}\t{}\t{n}\t{k}\t{p}\t{}\t{}\t{frontier}",
                coords(q),
                labels.len(),
                list(&v),
                list(&w)
            )
            .unwrap();
            if *h == cap {
                hard.push((q.x, q.y));
            }
        }
        let a = self.atoms.len();
        println!("FACTORS {id} pure={pure:?} total={hist:?} extra={extra:?}");
        println!("WORDS atoms={a} pair_inserts={} keys={} tied_labels={} trials={} probes={} replay_steps={} queries={} selected_steps={lengths}",a*(a+1)/2,self.small.len(),self.tested,self.branches,self.probes,self.checks,targets.len());
        println!("EXTREMAL {id} {hard:?}");
        std::fs::write(format!("{folder}/atoms-{id}.tsv"), dictionary).unwrap();
        std::fs::write(format!("{folder}/points-{id}.tsv"), table).unwrap();
        let path = format!("{folder}/minima-{id}.tsv");
        std::fs::write(&path, compact).unwrap();
        join::readback(&path, fibre, self.lat, self.atoms, answers);
        join::check(
            fibre,
            self.lat,
            self.atoms,
            targets,
            answers,
            &requirements,
            false,
        );
        if self.lat.h > 4 {
            join::check(
                fibre,
                self.lat,
                self.atoms,
                targets,
                answers,
                &requirements,
                true,
            );
        }
        selected
    }
}
