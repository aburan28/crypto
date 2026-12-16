// A single additive coefficient test in F_p. The table stores whole residues.
include!("field.rs");

const EMPTY: F = u64::MAX;
struct Index {
    table: Vec<F>,
    shift: u32,
    size: usize,
}
impl Index {
    fn new(n: usize) -> Self {
        let width = (2 * n).next_power_of_two();
        Self {
            table: vec![EMPTY; width],
            shift: 64 - width.trailing_zeros(),
            size: 0,
        }
    }
    #[inline(always)]
    fn start(&self, v: F) -> usize {
        (v.wrapping_mul(0x9e3779b97f4a7c15) >> self.shift) as usize
    }
    #[inline(always)]
    fn slot(&self, v: F) -> usize {
        let mut i = self.start(v);
        while self.table[i] != EMPTY && self.table[i] != v {
            i = (i + 1) & (self.table.len() - 1);
        }
        i
    }
    fn insert(&mut self, v: F) {
        let i = self.slot(v);
        if self.table[i] == EMPTY {
            self.table[i] = v;
            self.size += 1;
        }
    }
    fn count(&self, queries: &[F]) -> usize {
        let mut n = 0;
        for block in queries.chunks(32) {
            #[cfg(target_arch = "x86_64")]
            for &v in block {
                // Only hints for valid addresses. The reads below decide membership.
                use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
                let ptr = &self.table[self.start(v)] as *const F;
                unsafe {
                    _mm_prefetch(ptr.cast(), _MM_HINT_T0);
                }
            }
            for &v in block {
                n += usize::from(self.table[self.slot(v)] == v);
            }
        }
        n
    }
}

fn multisets(n: usize, r: usize) -> usize {
    (1..=r).fold(1, |x, k| x * (n + k - 1) / k)
}
fn scan(block: &[F], target: F, idx: &Index) -> (usize, usize) {
    let n = block.len();
    let z = std::thread::scope(|s| {
        let mut jobs = Vec::new();
        for id in 0..4 {
            jobs.push(s.spawn(move || {
                let mut count = 0;
                let mut hits = 0;
                let mut q = vec![0; n];
                for a in (id..n).step_by(4) {
                    for b in a..n {
                        let t = sub(target, add(block[a], block[b]));
                        for k in b..n {
                            let u = sub(t, block[k]);
                            for (out, &v) in q[k..].iter_mut().zip(&block[k..]) {
                                *out = sub(u, v);
                            }
                            hits += idx.count(&q[k..]);
                            count += n - k;
                        }
                    }
                }
                (count, hits)
            }));
        }
        jobs.into_iter()
            .map(|j| j.join().unwrap())
            .fold((0, 0), |(n, h), (i, j)| (n + i, h + j))
    });
    assert_eq!(z.0, multisets(n, 4));
    z
}
fn direct(x: &[F], target: F, k: usize) -> usize {
    if k == 0 {
        return usize::from(target == 0);
    }
    x.iter().map(|&a| direct(x, sub(target, a), k - 1)).sum()
}
fn check(name: &str, x: &[F], c: F, target: F) {
    let mut idx = Index::new(multisets(x.len(), 3));
    let mut visits = 0;
    for i in 0..x.len() {
        for j in i..x.len() {
            let z = add(x[i], x[j]);
            for &a in &x[j..] {
                idx.insert(add(z, a));
                visits += 1;
            }
        }
    }
    assert_eq!(visits, multisets(x.len(), 3));
    let split = x.len().div_ceil(2);
    let (na, ha) = scan(&x[..split], target, &idx);
    let (nb, hb) = scan(&x[split..], target, &idx);
    let raw = if x.len() < 10 {
        let n = direct(x, target, 7);
        assert_eq!(n > 0, ha + hb > 0);
        n.to_string()
    } else {
        "-".to_owned()
    };
    println!(
        "{name},{c},{target},{},{visits},{},{na},{nb},{ha},{hb},{raw}",
        x.len(),
        idx.size
    );
}
fn main() {
    println!("case,anchor,target,letters,triples,support,first_quads,second_quads,first_hits,second_hits,tiny_ordered");
    for t in [7, 20, 50] {
        check("tiny", &[1, 2, 3, 4, 5, 6, 7], 0, t);
    }
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args == ["--small"] {
        return;
    }
    assert!(args.is_empty());
    let mut x = roots();
    let c = *x.iter().find(|&&a| lifts(a) && !lifts(P - a)).unwrap();
    x.retain(|&v| v != P - c);
    assert_eq!(x.len(), 1023);
    check("roots", &x, c, P - c);
}
