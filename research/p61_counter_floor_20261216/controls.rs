// rustc --edition=2021 -D warnings -C overflow-checks=yes -O controls.rs -o /tmp/selector-check
// /tmp/selector-check | cmp - controls.csv
// Only the threshold and visited selector literals contribute to this projection.
// Both flags and the frame length are supplied as observations.
#[derive(Default)]
struct Trace {
    visits: Vec<u64>,
    increments: u64,
    pushes: u64,
    move_steps: u64,
}

impl Trace {
    fn charge(&self) -> u64 {
        self.pushes + self.move_steps
    }

    fn literal(&mut self, k: u64) {
        self.visits.push(k);
        // Reset to zero. Each increment pushes one mark onto the j old marks,
        // then transfers the marked stack, including the final empty read.
        for j in 0..k {
            self.increments += 1;
            let before = self.charge();
            self.pushes += 1;
            let mut marks = j + 1;
            loop {
                self.move_steps += 1;
                if marks == 0 {
                    break;
                }
                marks -= 1;
                self.move_steps += 1;
            }
            assert_eq!(self.charge() - before, 2 * j + 4);
        }
    }
}

enum Mode {
    Selected,
    // Negative controls still respect the two gate outcomes.
    AllLiterals,
    Inclusive,
}

fn simulate(t: u64, ell: u64, first: bool, second: bool, mode: Mode) -> Trace {
    let mut trace = Trace::default();
    if !first {
        return trace;
    }
    if !second {
        return trace;
    }
    // k=t is the outer guard. At every later comparison the assignment
    // of k has already occurred, even at equality. D(0) contributes nothing.
    let mut k = t;
    loop {
        trace.literal(k);
        let descend = match mode {
            Mode::Selected => ell < k,
            Mode::AllLiterals => true,
            Mode::Inclusive => ell <= k,
        };
        if !descend || k == 0 {
            return trace;
        }
        k -= 1;
    }
}

fn increments_below(n: u64) -> u64 {
    n * n.saturating_sub(1) / 2
}

fn fee_below(n: u64) -> u64 {
    n * n.saturating_sub(1) * (n + 4) / 3
}

fn verify(t: u64, ell: u64, pass: bool, trace: &Trace) {
    let (visits, inc, charge) = if !pass {
        (0, 0, 0)
    } else if ell < t {
        (
            t + 1 - ell,
            increments_below(t + 1) - increments_below(ell),
            fee_below(t + 1) - fee_below(ell),
        )
    } else {
        (1, t, t * (t + 3))
    };
    assert_eq!(trace.visits.len() as u64, visits);
    for (i, &k) in trace.visits.iter().enumerate() {
        assert_eq!(k, t - i as u64);
    }
    assert_eq!(trace.increments, inc);
    assert_eq!(trace.pushes, inc);
    assert_eq!(trace.move_steps, charge - inc);
    assert_eq!(trace.charge(), charge);
}

#[derive(Default)]
struct Totals {
    cases: u64,
    visits: u64,
    increments: u64,
    pushes: u64,
    moves: u64,
    full_visits: u64,
    full_fees: u64,
    le_visits: u64,
    le_fees: u64,
}

fn main() {
    let labels = [
        "reject00",
        "reject01",
        "reject10",
        "short_zero",
        "short_positive",
        "equal",
        "above",
    ];
    let mut rows: [Totals; 7] = Default::default();
    for t in 1..=48 {
        for ell in 0..=t + 2 {
            for (flags, (a, b)) in [(false, false), (false, true), (true, false), (true, true)]
                .into_iter()
                .enumerate()
            {
                let pass = a && b;
                let i = if !pass {
                    flags
                } else if ell == 0 {
                    3
                } else if ell < t {
                    4
                } else if ell == t {
                    5
                } else {
                    6
                };
                let selected = simulate(t, ell, a, b, Mode::Selected);
                verify(t, ell, pass, &selected);
                let full = simulate(t, ell, a, b, Mode::AllLiterals);
                let le = simulate(t, ell, a, b, Mode::Inclusive);
                let full_visits = selected.visits != full.visits;
                let full_fees = selected.charge() != full.charge();
                let le_visits = selected.visits != le.visits;
                let le_fees = selected.charge() != le.charge();
                // Adding a zero literal changes the trace but adds no charge.
                assert_eq!(full_visits, pass && ell > 0);
                assert_eq!(full_fees, pass && ell > 1 && t > 1);
                assert_eq!(le_visits, pass && (1..=t).contains(&ell));
                assert_eq!(le_fees, pass && (2..=t).contains(&ell));
                let r = &mut rows[i];
                r.cases += 1;
                r.visits += selected.visits.len() as u64;
                r.increments += selected.increments;
                r.pushes += selected.pushes;
                r.moves += selected.move_steps;
                r.full_visits += u64::from(full_visits);
                r.full_fees += u64::from(full_fees);
                r.le_visits += u64::from(le_visits);
                r.le_fees += u64::from(le_fees);
            }
        }
    }
    assert_eq!(rows.iter().map(|r| r.cases).sum::<u64>(), 5280);
    println!("route,cases,literal_visits,increments,pushes,move_steps,charge,all_visit_errors,all_charge_errors,le_visit_errors,le_charge_errors");
    for (label, r) in labels.into_iter().zip(rows) {
        println!(
            "{label},{},{},{},{},{},{},{},{},{},{}",
            r.cases,
            r.visits,
            r.increments,
            r.pushes,
            r.moves,
            r.pushes + r.moves,
            r.full_visits,
            r.full_fees,
            r.le_visits,
            r.le_fees
        );
    }
}
