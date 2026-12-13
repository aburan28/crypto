use super::*;
type Sink = BufWriter<std::fs::File>;
#[derive(Default)]
pub(super) struct Stats {
    pub old: [usize; 6],
    pub outside: usize,
    pub adds: usize,
    pub evals: usize,
    dist: BTreeMap<(u8, u8, u8), usize>,
    cases: BTreeMap<(u8, u8, String), String>,
    orbits: usize,
    fixed: usize,
    infinity: usize,
    ties: usize,
    bin: Option<Sink>,
    high: Option<Sink>,
}
impl Stats {
    pub fn new(id: usize, out: &str) -> Self {
        let writer = |name: &str| {
            BufWriter::new(std::fs::File::create(format!("{out}/{name}-{id}.bin")).unwrap())
        };
        Self {
            bin: Some(writer("lookup")),
            high: Some(writer("upper")),
            ..Self::default()
        }
    }
    pub fn record(&mut self, sweep: &Sweep, s: u64, p: u64, t: &Target, hits: &[i32]) -> Pair {
        let q = t.q;
        let n = weight(q);
        self.orbits += 1;
        self.fixed += usize::from(n == 1);
        if s == p {
            self.infinity += n
        }
        self.ties += hits.len();
        if let Some(count) = t.n {
            assert_eq!(hits.len(), count)
        }
        let label = |i: i32| orient(sweep.entries[position(i)].v, i);
        let price = |i: i32| sweep.prices[position(i)];
        let k = *hits.iter().min_by_key(|&&i| price(i).cap).unwrap();
        let mut ans = price(k);
        if k < 0 {
            ans.word = ans.word.map(flip)
        }
        let orig = price(*hits.iter().find(|&&i| label(i) == t.v).unwrap()).cap;
        assert!(orig >= ans.cap);
        assert_eq!(orig == NEVER, t.len == 5);
        assert_eq!(ans.cap == NEVER, t.len == 5);
        assert!(ans.cap > 0);
        *self.dist.entry((t.len, ans.cap, orig)).or_default() += n;
        let bin = self.bin.as_mut().unwrap();
        for v in [s, q.x, q.y] {
            bin.write_all(&u16::try_from(v).unwrap().to_le_bytes())
                .unwrap()
        }
        bin.write_all(&[t.h, t.len, ans.cap, orig]).unwrap();
        bin.write_all(&u16::try_from(hits.len()).unwrap().to_le_bytes())
            .unwrap();
        for j in ans.word {
            bin.write_all(&i16::try_from(j).unwrap().to_le_bytes())
                .unwrap()
        }
        if t.h > 18 {
            let sink = self.high.as_mut().unwrap();
            for &i in hits {
                sink.write_all(&label(i).map(|x| i8::try_from(x).unwrap() as u8))
                    .unwrap()
            }
        }
        for (take, case) in [
            (true, "first"),
            (n == 1, "fixed"),
            (s == p, "infinity"),
            (orig != ans.cap, "improved"),
        ] {
            if take {
                self.cases
                    .entry((t.len, ans.cap, case.to_string()))
                    .or_insert_with(|| {
                        let ties = hits
                            .iter()
                            .map(|&i| list(&label(i)))
                            .collect::<Vec<_>>()
                            .join(";");
                        format!(
                            "{case}\t{s}\t{}\t{}\t{}\t{}\t{orig}\t{}\t{}\t{ties}\n",
                            coords(q),
                            t.h,
                            t.len,
                            ans.cap,
                            list(&ans.word),
                            list(&t.v)
                        )
                    });
            }
        }
        ans
    }
    pub fn finish(mut self, id: usize, out: &str, letters: &[Letter]) {
        self.bin.take().unwrap().flush().unwrap();
        self.high.take().unwrap().flush().unwrap();
        let mut counts = String::from("cap\tadded\tpadded\tthree_miss\tfour_miss\tfive_miss\n");
        let old = letters.partition_point(|a| a.cap == 0);
        let mut last = -1;
        for a in letters {
            if a.cap == last {
                continue;
            }
            last = a.cap;
            let n = letters.partition_point(|x| x.cap <= last);
            let mut fail = [0usize; 3];
            for (&(l, b, _), &v) in &self.dist {
                if i32::from(b) > last {
                    fail[l as usize - 3] += v
                }
            }
            writeln!(
                counts,
                "{last}\t{}\t{n}\t{}\t{}\t{}",
                (n - old) / 2,
                fail[0],
                fail[1],
                fail[2]
            )
            .unwrap();
        }
        let mut joint = String::from("old\tleast\tselected\tpoints\n");
        let mut diff = 0;
        for ((l, b, c), v) in self.dist {
            if b != c {
                diff += v
            }
            writeln!(joint, "{l}\t{b}\t{c}\t{v}").unwrap();
        }
        let mut cases =
            String::from("case\ts\tx\ty\theight\told\tcap\tselected\tword\toriginal\tlabels\n");
        for s in self.cases.into_values() {
            cases += &s
        }
        print!("TWO id={id} old={:?} outside={} orbits={} fixed={} infinity={} ties={} improved={diff} sweep_adds={} evals={}\n{counts}",self.old,self.outside,self.orbits,self.fixed,self.infinity,self.ties,self.adds,self.evals);
        for (name, v) in [("counts", counts), ("joint", joint), ("examples", cases)] {
            std::fs::write(format!("{out}/{name}-{id}.tsv"), v).unwrap()
        }
    }
}
