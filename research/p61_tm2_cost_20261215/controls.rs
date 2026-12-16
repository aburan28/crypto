// Trace only the unary push and move in each increment of the length tests.
#[derive(Default)]
struct Trace {
    pushes: u64,
    reads: u64,
    empty_reads: u64,
    peak: u64,
    visits: Vec<u64>,
}

impl Trace {
    fn assign(&mut self, k: u64) {
        self.visits.push(k);
        let mut register = Vec::new(); // reset
        for _ in 0..k {
            let mut a = register.clone(); // get
            a.push(true);
            self.pushes += 1;
            self.peak = self.peak.max(a.len() as u64);
            let mut v = Vec::new();
            loop {
                self.reads += 1;
                match a.pop() {
                    Some(mark) => {
                        v.push(mark);
                        self.pushes += 1;
                    }
                    None => {
                        self.empty_reads += 1;
                        break;
                    }
                }
            }
            register = v; // put
        }
        assert_eq!(register, vec![true; k as usize]);
    }

    fn cost(&self) -> u64 {
        self.pushes + self.reads
    }
}

fn trace(t: u64, ell: u64) -> Trace {
    assert!(ell < t);
    let mut run = Trace::default();
    run.assign(t); // outer guard
    let mut k = t;
    while ell < k {
        k -= 1;
        run.assign(k);
    }
    run
}

fn expected(t: u64, ell: u64) -> u64 {
    let through = |n: u64| n * (n + 1) * (n + 5) / 3;
    through(t) - if ell == 0 { 0 } else { through(ell - 1) }
}

fn main() {
    println!("threshold,paths,minimum,maximum,peak");
    for t in 1..=32 {
        let mut lo = u64::MAX;
        let mut hi = 0;
        let mut peak = 0;
        for ell in 0..t {
            let run = trace(t, ell);
            assert_eq!(run.visits, (ell..=t).rev().collect::<Vec<_>>());
            assert_eq!(run.cost(), expected(t, ell));
            assert_eq!(run.peak, t);
            assert_eq!(run.empty_reads, (ell..=t).sum::<u64>());
            lo = lo.min(run.cost());
            hi = hi.max(run.cost());
            peak = peak.max(run.peak);
        }
        println!("{t},{t},{lo},{hi},{peak}");
    }
}

#[test]
fn zero_assignment_is_visited() {
    let run = trace(1, 0);
    assert_eq!(run.visits, [1, 0]);
    assert_eq!((run.pushes, run.reads, run.empty_reads), (2, 2, 1));
    assert_eq!(run.cost(), expected(1, 0));
}

#[test]
fn missing_events_change_the_result() {
    let run = trace(4, 2);
    assert_eq!(run.visits, [4, 3, 2]);
    assert_eq!(run.empty_reads, 9);
    let total = expected(4, 2);
    assert_eq!(total, 56);
    assert_eq!(run.cost(), total);
    assert_ne!(run.cost() - run.empty_reads, total);
    assert_ne!(trace(3, 2).cost(), total); // omit guard
    assert_ne!(trace(4, 3).cost(), total); // omit last assignment
}

#[test]
fn unshared_tree_addresses() {
    // Emit only the branch reads and the initial pushes in every leaf reset.
    fn emit(depth: u32, code: &mut Vec<bool>) {
        if depth == 0 {
            for _ in 0..1407 {
                code.push(true);
            }
        } else {
            code.push(false);
            emit(depth - 1, code);
            emit(depth - 1, code);
        }
    }
    for depth in 0..=10 {
        let mut code = Vec::new();
        emit(depth, &mut code);
        let leaves = 1usize << depth;
        assert_eq!(code.len(), 1407 * leaves + leaves - 1);
        assert_eq!(code.iter().filter(|&&push| push).count(), 1407 * leaves);
    }
}
