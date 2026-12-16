// Exhaustive finite checks of the two predictors on integer vectors.
// Fractions are reduced. Run both builds with overflow checks enabled.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Ratio(u128, u128);

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl Ratio {
    fn new(n: u128, d: u128) -> Self {
        assert!(d > 0);
        let g = gcd(n, d);
        Self(n / g, d / g)
    }

    fn add(self, b: Self) -> Self {
        let g = gcd(self.1, b.1);
        let (l, r) = (b.1 / g, self.1 / g);
        Self::new(self.0 * l + b.0 * r, self.1 * l)
    }

    fn mul(self, b: Self) -> Self {
        let (g, h) = (gcd(self.0, b.1), gcd(self.1, b.0));
        Self((self.0 / g) * (b.0 / h), (self.1 / h) * (b.1 / g))
    }
}

type Row = [i8; 7];

// Each coefficient contributes its signed coordinate once per unit.
fn expand(coefficients: &[i8]) -> Row {
    let mut row = [0; 7];
    let mut n = 0;
    for (i, &x) in coefficients.iter().enumerate() {
        for _ in 0..x.unsigned_abs() {
            row[n] = x.signum() * (i as i8 + 1);
            n += 1;
        }
    }
    assert!(n > 0);
    row
}

fn raw(dict: &[Row], row: &Row, t: usize) -> Ratio {
    let count = |len| dict.iter().filter(|x| x[..len] == row[..len]).count() as u128;
    Ratio::new(count(t + 1), count(t))
}

// Bit 0 stands for padding. Each other set bit allows both signs.
fn alphabet(rows: &[Row]) -> u16 {
    rows.iter().flatten().fold(1, |mask, x| mask | (1 << x.unsigned_abs()))
}

fn predict(p: Ratio, mask: u16, bit: u16) -> Ratio {
    let size = 2 * mask.count_ones() - 1;
    let copy = Ratio::new(u128::from(mask & bit != 0), u128::from(size));
    p.add(copy).mul(Ratio(1, 2))
}

fn check(name: &str, vectors: &[&[i8]], k: usize) {
    let dict: Vec<_> = vectors.iter().map(|x| expand(x)).collect();
    let m = dict.len();
    let tuples = m.pow(k as u32);
    let mut mass = Ratio(0, 1);
    let (mut good, mut repeats, mut verified, mut wrong) = (0, 0, 0, 0);
    for mut index in 0..tuples {
        let rows: Vec<_> = (0..k).map(|_| {
            let row = dict[index % m];
            index /= m;
            row
        }).collect();

        // Compare whole-row incidence against counting units separately.
        let mut incidence = [0; 8];
        let mut units = [0; 8];
        for row in &rows {
            for (t, &x) in row.iter().enumerate() {
                let i = x.unsigned_abs() as usize;
                units[i] += 1;
                if !row[..t].iter().any(|y| y.unsigned_abs() == x.unsigned_abs()) {
                    incidence[i] += 1;
                }
            }
        }
        let accepted = !incidence[1..].contains(&1);
        let false_positive = !accepted && !units[1..].contains(&1);
        let mut probability = Ratio(1, 1);
        let mut missing = false;
        for (i, row) in rows.iter().enumerate() {
            let before = alphabet(&rows[..i]);
            let after = alphabet(&rows[i + 1..]);
            let mut fresh = Ratio(1, 1);
            for (t, x) in row.iter().enumerate() {
                let bit = 1 << x.unsigned_abs();
                let p = raw(&dict, row, t);
                fresh = fresh.mul(p);
                let forward = predict(p, before, bit);
                probability = probability.mul(forward);
                missing |= (before | after) & bit == 0;
                if accepted {
                    // Reversing the order of rows leaves each row intact.
                    // Multiply these local bounds, then use the telescoping
                    // fresh product below. This avoids giant tuple powers.
                    let product = forward.mul(predict(p, after, bit));
                    assert!(product.0 * 56 * k as u128 * p.1 >= product.1 * p.0);
                    verified += 1;
                }
            }
            assert_eq!(fresh, Ratio(1, m as u128));
        }
        assert_eq!(!missing, accepted);
        if false_positive {
            assert!(missing);
            wrong += 1;
        }
        if accepted {
            good += 1;
            repeats += usize::from(rows.iter().enumerate().any(|(i, x)| rows[..i].contains(x)));
        }
        mass = mass.add(probability);
    }
    assert!(mass.0 > 0 && mass.0 <= mass.1);
    assert_eq!(verified, good * k * 7);
    assert!(repeats >= m);
    if name == "mixed" {
        // One (2,1) and k-1 copies of (0,1) pass the wrong test.
        assert!(wrong >= k);
    }
    let Ratio(num, den) = mass;
    println!("{name},{m},{k},{tuples},{good},{repeats},{verified},{wrong},{num},{den}");
}

fn main() {
    println!("case,rows,k,tuples,no_singletons,good_with_repeats,token_products,unit_test_false_positives,mass_num,mass_den");
    for k in 2..=4 {
        check("mixed", &[&[2, 1], &[0, 1], &[1, -1]], k);
        check("full", &[
            &[1, 1, 1, 1, 1, 1, 1],
            &[1, 1, -1, -1, -1, -1, 1],
            &[1, -1, 1, 1, -1, 1, 1],
            &[1, -1, -1, 1, 1, -1, 1],
        ], k);
    }
    for k in 2..=3 {
        check("triangle", &[
            &[1, 1, 0], &[0, 1, 1], &[1, 0, -1], &[2, 0, 1], &[0, 2, -1],
        ], k);
    }
}
