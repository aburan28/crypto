// Finite scalar moment identities over F_1009. Fixed fixtures, no input.
// Polynomials have ascending coefficients, with the zero polynomial empty.
const P: i64 = 1009;
type Poly = Vec<i64>;

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn inverse(x: i64) -> i64 {
    let (mut y, mut r, mut e) = (x, 1, P - 2);
    while e != 0 {
        if e & 1 != 0 {
            r = r * y % P;
        }
        y = y * y % P;
        e /= 2;
    }
    assert_eq!(x * r % P, 1);
    r
}

fn times(a: &[i64], b: &[i64]) -> Poly {
    let mut c = vec![0; a.len() + b.len()];
    for (i, &u) in a.iter().enumerate().filter(|(_, u)| **u != 0) {
        for (j, &v) in b.iter().enumerate() {
            c[i + j] = (c[i + j] + u * v) % P;
        }
    }
    trim(c)
}

fn subtract(mut a: Poly, b: &[i64]) -> Poly {
    a.resize(a.len().max(b.len()), 0);
    for (x, y) in a.iter_mut().zip(b) {
        *x = (*x - y).rem_euclid(P);
    }
    trim(a)
}

fn divide(mut a: Poly, b: &[i64]) -> (Poly, Poly) {
    let z = inverse(*b.last().unwrap());
    let mut q = vec![0; (a.len() + 1).saturating_sub(b.len())];
    while a.len() >= b.len() {
        let k = a.len() - b.len();
        let c = a.last().unwrap() * z % P;
        q[k] = c;
        for (x, y) in a[k..].iter_mut().zip(b) {
            *x = (*x - c * y).rem_euclid(P);
        }
        a = trim(a);
    }
    (trim(q), a)
}

fn cancel(a: Poly, b: Poly) -> (Poly, Poly, bool) {
    let (mut x, mut y) = (a.clone(), b.clone());
    while !y.is_empty() {
        let r = divide(x, &y).1;
        (x, y) = (y, r);
    }
    let (mut u, r) = divide(a, &x);
    let (mut v, s) = divide(b, &x);
    assert!(r.is_empty() && s.is_empty());
    let scale = inverse(v[0]);
    for c in u.iter_mut().chain(&mut v) {
        *c = *c * scale % P;
    }
    (u, v, x.len() > 1)
}

fn matches(prefix: &[i64], r: &Poly, v: &Poly) -> bool {
    let mut a = times(prefix, v);
    a.truncate(prefix.len());
    trim(a) == *r
}

// The reconstruction sees only 2m moments, never the number of terms.
fn stopped(prefix: &[i64]) -> (Poly, Poly, bool) {
    let n = prefix.len();
    let mut x = vec![0; n + 1];
    x[n] = 1;
    let mut y = trim(prefix.to_vec());
    let (mut u, mut v) = (vec![], vec![1]);
    while y.len() > n / 2 {
        let (q, next) = divide(x, &y);
        let coeff = subtract(u, &times(&q, &v));
        assert_eq!(coeff.len() + y.len(), n + 2);
        (x, y) = (y, next);
        (u, v) = (v, coeff);
    }
    assert!(v.len() <= n / 2 + 1 && matches(prefix, &y, &v));
    cancel(y, v)
}

// A separate elimination check on the small square Hankel matrices.
fn singular(s: &[i64], m: usize) -> bool {
    let mut h: Vec<_> = (0..m).map(|i| s[i..i + m].to_vec()).collect();
    for i in 0..m {
        let Some(pivot) = (i..m).find(|&j| h[j][i] != 0) else {
            return true;
        };
        h.swap(i, pivot);
        let z = inverse(h[i][i]);
        for j in i + 1..m {
            let c = z * h[j][i] % P;
            for k in i..m {
                h[j][k] = (h[j][k] - c * h[i][k]).rem_euclid(P);
            }
        }
    }
    false
}

#[derive(Default)]
struct Checks {
    examples: usize,
    trials: usize,
    short_singular: usize,
    short_zero: usize,
    short_plausible: usize,
    cancelled: usize,
    lost_precision: usize,
    exact: usize,
    padded: usize,
    above_char: usize,
}

impl Checks {
    fn fixture(&mut self, terms: &[(i64, i64)]) {
        self.examples += 1;
        let t = terms.len();
        let last = t.next_power_of_two();
        let mut s = vec![0; 2 * last];
        let (mut num, mut den) = (vec![], vec![1]);
        for (i, &(x, w)) in terms.iter().enumerate() {
            assert!((1..P).contains(&x) && (1..P).contains(&w));
            assert!(terms[..i].iter().all(|&(a, _)| a != x));
            // Independent reference series and exact partial fraction sum.
            let mut v = w;
            for y in &mut s {
                *y = (*y + v) % P;
                v = v * x % P;
            }
            num = subtract(times(&num, &[1, P - x]), &times(&den, &[P - w]));
            den = times(&den, &[1, P - x]);
        }
        assert!(matches(&s, &num, &den));
        assert_eq!(den.len(), t + 1);
        // Doubling until the fixed reference certificate is correct.
        let mut m = 1;
        loop {
            let prefix = &s[..2 * m];
            let (u, v, reduced) = stopped(prefix);
            self.trials += 1;
            self.cancelled += usize::from(reduced);
            self.above_char += usize::from(m > P as usize);
            let agrees = matches(prefix, &u, &v);
            self.lost_precision += usize::from(!agrees);
            let correct = (u == num) && (v == den);
            assert_eq!(correct, m >= t);
            if m <= 16 {
                let defect = singular(prefix, m);
                if m < t {
                    self.short_singular += usize::from(defect);
                } else {
                    assert_eq!(defect, m > t);
                }
            }
            if correct {
                assert!(agrees && m == last && m < 2 * t);
                self.exact += 1;
                self.padded += usize::from(m > t);
                break;
            }
            self.short_zero += usize::from(prefix.iter().all(|&z| z == 0));
            self.short_plausible += usize::from(agrees && u.len() < v.len() && v.len() == m + 1);
            m *= 2;
        }
    }

    fn emit(&self, name: &str) {
        assert_eq!(self.examples, self.exact);
        println!(
            "{name},{},{},{},{},{},{},{},{},{},{}",
            self.examples,
            self.trials,
            self.short_singular,
            self.short_zero,
            self.short_plausible,
            self.cancelled,
            self.lost_precision,
            self.exact,
            self.padded,
            self.above_char
        );
    }
}

fn main() {
    println!("case,examples,trials,short_singular_m_le_16,short_zero,short_plausible,gcd_cancelled,lost_precision,exact,padded,m_above_1009");
    // True support {2,4}. Its first two moments also fit 2/(1-3X).
    assert_eq!(stopped(&[2, 6]), (vec![2], vec![1, P - 3], false));
    assert!(!matches(&[2, 6, 20], &vec![2], &vec![1, P - 3]));
    let mut cases = Checks::default();
    cases.fixture(&[(2, 1), (4, 1)]);
    cases.fixture(&[(1, 1), (2, P - 2), (3, 1)]);
    cases.fixture(&[(1, 1), (P - 1, P - 1)]);
    assert!(cases.short_singular > 0 && cases.short_zero > 0 && cases.short_plausible > 0);
    cases.emit("edge");

    let mut grid = Checks::default();
    for mut code in 1..5usize.pow(5) {
        let mut terms = Vec::new();
        for x in 1..=5 {
            let w = [0, 1, P - 1, 2, P - 2][code % 5];
            code /= 5;
            if w != 0 {
                terms.push((x, w));
            }
        }
        grid.fixture(&terms);
    }
    assert_eq!(grid.examples, 3124);
    grid.emit("five_nodes");

    // There are only 1008 distinct nonzero nodes. The stopping guess,
    // unlike the number of nodes, can exceed the characteristic.
    let mut full = Checks::default();
    full.fixture(&(1..P).map(|x| (x, 1)).collect::<Vec<_>>());
    assert_eq!(full.above_char, 1);
    assert!(full.lost_precision > 0 && full.cancelled > 0);
    full.emit("all_nonzero");
}
