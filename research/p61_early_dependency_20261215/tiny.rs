// Exhaustive signed integer row catalogs. A key is just a menu index.
use std::collections::BTreeSet;

const P: i16 = 17;
const DIM: usize = 4;
const LIMIT: usize = 5;
type Row = [i16; DIM];
type Menu = Vec<Vec<Row>>;

fn canonical(mut x: Row) -> Row {
    if x.iter().find(|&&a| a != 0).is_some_and(|&a| a < 0) {
        x = x.map(|a| -a);
    }
    x
}

fn choose(n: usize, k: usize) -> usize {
    (0..k).fold(1, |v, j| v * (n - j) / (j + 1))
}

fn bound(d: usize) -> usize {
    (1..=7.min(d))
        .map(|i| (1 << (i - 1)) * choose(d, i) * choose(7, i))
        .sum::<usize>() - d
}

// Enumerate all vectors, not just rows appearing in a menu. Projections
// can have even norm. Include those when checking the count V(d).
fn universe(d: usize, odd_only: bool) -> BTreeSet<Row> {
    let mut all = BTreeSet::new();
    for mut code in 0..15usize.pow(d as u32) {
        let mut row = [0; DIM];
        for x in &mut row[..d] {
            *x = (code % 15) as i16 - 7;
            code /= 15;
        }
        let norm = row.iter().map(|x| x.abs()).sum::<i16>();
        if (1..=7).contains(&norm) && (!odd_only || norm % 2 == 1)
            && row.iter().all(|x| x.abs() < 7)
        {
            all.insert(canonical(row));
        }
    }
    all
}

// Reduced echelon rows, indexed by pivot column. Zero means no pivot.
#[derive(Clone, Copy, Default, Eq, Ord, PartialEq, PartialOrd)]
struct Span([Row; DIM]);

fn subtract(x: &mut Row, row: Row, scale: i16) {
    for i in 0..DIM {
        x[i] = (x[i] - scale * row[i]).rem_euclid(P);
    }
}

impl Span {
    fn insert(&mut self, mut x: Row) -> bool {
        for i in 0..DIM {
            if self.0[i][i] == 1 {
                let a = x[i];
                subtract(&mut x, self.0[i], a);
            }
        }
        let Some(p) = x.iter().position(|&a| a != 0) else { return false };
        let inv = (1..P).find(|&a| (a * x[p]).rem_euclid(P) == 1).unwrap();
        x = x.map(|v| (v * inv).rem_euclid(P));
        for old in &mut self.0 {
            let a = old[p];
            if a != 0 { subtract(old, x, a); }
        }
        self.0[p] = x;
        true
    }

    // The pivot coordinates of x fix its coefficients in the reduced basis.
    fn contains(&self, x: Row) -> bool {
        (0..DIM).all(|j| {
            let y: i16 = (0..DIM).map(|i| x[i] * self.0[i][j]).sum();
            (x[j] - y).rem_euclid(P) == 0
        })
    }

    fn check_projection(&self, d: usize, all: &BTreeSet<Row>) -> usize {
        let pivots: Vec<_> = (0..DIM).filter(|&i| self.0[i][i] == 1).collect();
        assert_eq!(pivots.len(), d);
        let mut seen = BTreeSet::new();
        for &x in all {
            if self.contains(x) {
                let mut projected = [0; DIM];
                for (j, &p) in pivots.iter().enumerate() { projected[j] = x[p]; }
                assert_ne!(projected, [0; DIM]);
                assert!(seen.insert(canonical(projected)));
            }
        }
        assert!(seen.len() <= bound(d));
        seen.len()
    }
}

fn independent(rows: &[Row]) -> Option<Span> {
    let mut span = Span::default();
    rows.iter().all(|&x| span.insert(x)).then_some(span)
}

// Inspect every subset of at least two positions for the support condition.
fn core(rows: &[Row]) -> bool {
    (1..1usize << rows.len()).any(|mask| {
        mask.count_ones() >= 2 && (0..DIM).all(|j| {
            (0..rows.len()).filter(|&i| mask & (1 << i) != 0 && rows[i][j] != 0).count() != 1
        })
    })
}

// The same key can have independent choices at different hits. Restricting
// keys to the identity sequence instead generates all static policies.
fn choices(menu: &Menu, keys: &[usize], mut emit: impl FnMut(&[Row])) {
    let total = keys.iter().map(|&k| menu[k].len()).product();
    for mut code in 0..total {
        let mut rows = Vec::with_capacity(keys.len());
        for &key in keys {
            rows.push(menu[key][code % menu[key].len()]);
            code /= menu[key].len();
        }
        emit(&rows);
    }
}

#[derive(Default)]
struct Hazard {
    prefixes: usize,
    extensions: usize,
    max_keys: usize,
    spans: BTreeSet<Span>,
}

impl Hazard {
    fn add(&mut self, span: Span, d: usize, policy: &[Row]) {
        let count = policy.iter().filter(|&&x| span.contains(x)).count();
        assert!(count <= bound(d));
        self.prefixes += 1;
        self.extensions += count;
        self.max_keys = self.max_keys.max(count);
        self.spans.insert(span);
    }
}

fn catalog(name: &str, menu: Menu, all: &BTreeSet<Row>) {
    // Different keys have disjoint sign classes. Repeats come from the draws.
    let mut used = BTreeSet::new();
    for x in menu.iter().flatten() {
        assert!(all.contains(&canonical(*x)) && used.insert(canonical(*x)));
    }
    let keys = menu.len();
    let mut policies = Vec::new();
    choices(&menu, &(0..keys).collect::<Vec<_>>(), |p| policies.push(p.to_vec()));
    let mut hazard = Hazard::default();
    for p in &policies { hazard.add(Span::default(), 0, p); }
    let mut previous = vec![(false, false)];
    let mut prior_static = 0;
    let mut wins = 0;
    for hits in 1..=LIMIT {
        let sequences = keys.pow(hits as u32);
        let mut next = Hazard::default();
        let mut events = Vec::with_capacity(sequences);
        let mut fixed = vec![0; policies.len()];
        let mut fixed_unique = vec![0; policies.len()];
        let (mut unique, mut any_unique, mut by_any, mut core_only) = (0, 0, 0, 0);
        let (mut first_fixed, mut first_any) = (0, 0);
        let (mut choices_total, mut dependent, mut independent_core) = (0, 0, 0);
        for code in 0..sequences {
            let mut draws = [0; LIMIT];
            let mut state = code;
            for key in &mut draws[..hits] {
                *key = state % keys;
                state /= keys;
            }
            let draws = &draws[..hits];
            let distinct = draws.iter().enumerate().all(|(i, x)| !draws[..i].contains(x));
            unique += usize::from(distinct);
            let (mut possible, mut supports) = (false, false);
            choices(&menu, draws, |rows| {
                let lost = independent(rows).is_none();
                let has_core = core(rows);
                assert!(!lost || has_core, "dependent without a core: {rows:?}");
                choices_total += 1;
                dependent += usize::from(lost);
                independent_core += usize::from(has_core && !lost);
                possible |= lost;
                supports |= has_core;
            });
            let (mut baseline, mut some_static) = (false, false);
            for (i, p) in policies.iter().enumerate() {
                let mut rows = [[0; DIM]; LIMIT];
                for (j, &key) in draws.iter().enumerate() { rows[j] = p[key]; }
                if let Some(span) = independent(&rows[..hits]) {
                    assert!(distinct);
                    if hits < LIMIT { next.add(span, hits, p); }
                } else {
                    fixed[i] += 1;
                    fixed_unique[i] += usize::from(distinct);
                    baseline |= i == 0;
                    some_static = true;
                }
            }
            // A policy can be selected after this stream. That is stronger
            // than using the same preselected policy across all streams.
            assert_eq!(possible, some_static);
            let (prior_fixed, prior_any) = previous[code % previous.len()];
            assert!((!prior_fixed || baseline) && (!prior_any || possible));
            first_fixed += usize::from(baseline && !prior_fixed);
            first_any += usize::from(possible && !prior_any);
            by_any += usize::from(possible);
            any_unique += usize::from(possible && distinct);
            core_only += usize::from(supports && !possible);
            events.push((baseline, possible));
        }
        let total_static = fixed.iter().sum::<usize>();
        assert_eq!(total_static, prior_static * keys + hazard.extensions);
        assert_eq!(hazard.prefixes, previous.len() * policies.len() - prior_static);
        for (&count, &without) in fixed.iter().zip(&fixed_unique) {
            assert_eq!(count - without, sequences - unique);
            assert!(without * sequences <= count * unique);
        }
        assert!(any_unique * sequences <= by_any * unique);
        let best = *fixed.iter().max().unwrap();
        assert!(fixed[0] <= best && best <= by_any);
        wins += by_any - best;
        let d = hits - 1;
        let max_all = hazard.spans.iter()
            .map(|s| s.check_projection(d, all)).max().unwrap_or(0);
        assert!(hazard.max_keys <= max_all);
        let fields = [
            keys, hits, policies.len(), sequences, unique, fixed[0], best, by_any,
            first_fixed, first_any, any_unique, core_only, choices_total, dependent,
            independent_core, hazard.prefixes, hazard.extensions, hazard.spans.len(),
            hazard.max_keys, max_all, bound(d),
        ];
        println!("{name},{}", fields.map(|x| x.to_string()).join(","));
        previous = events;
        prior_static = total_static;
        hazard = next;
    }
    assert_eq!(wins > 0, policies.len() > 1);
}

fn main() {
    let x = [1, 0, 0, 0];
    let y = [0, 1, 0, 0];
    let z = [0, 0, 1, 0];
    let w = [0, 0, 0, 1];
    let u = [1, 2, 0, 0];
    let v = [1, -2, 0, 0];
    // A support core does not force a dependence. The second pair has
    // determinant 17, so integer rank alone would also be a wrong test.
    assert!(core(&[u, v]) && independent(&[u, v]).is_some());
    assert!(independent(&[[4, 3, 0, 0], [-3, 2, 0, 0]]).is_none());
    for d in 0..=DIM { assert_eq!(universe(d, false).len(), bound(d)); }
    let all = universe(DIM, true);
    println!(concat!(
        "menu,keys,hits,policies,sequences,distinct_sequences,fixed_by,best_static_by,",
        "any_by,fixed_first,any_first,any_distinct_by,core_only,choice_lists,",
        "dependent_lists,independent_core_lists,prefix_tests,dependent_extensions,",
        "distinct_spans,max_menu_in_span,max_all_in_span,V"
    ));
    catalog("plain", vec![
        vec![u], vec![v], vec![[4, 3, 0, 0]], vec![[-3, 2, 0, 0]], vec![z], vec![w],
    ], &all);
    // For keys 0,1 choose z. For keys 0,2 choose x. No single fixed
    // choice for key 0 captures both pairs.
    catalog("pair", vec![
        vec![x, z], vec![[0, 0, 3, 0]], vec![[3, 0, 0, 0]], vec![y], vec![w], vec![u],
    ], &all);
    // For 0,1,2 choose x. For 0,1,3 choose y. The gain starts at hit 3.
    catalog("triple", vec![
        vec![x, y], vec![z], vec![[2, 0, 1, 0]], vec![[0, 2, 1, 0]], vec![w],
        vec![[0, 0, 1, -2]],
    ], &all);
}
