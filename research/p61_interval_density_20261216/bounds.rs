// Independent integer checks for the supporting line and both density bounds.
// rustc --edition=2021 -D warnings -C overflow-checks=yes bounds.rs -o /tmp/bounds
// /tmp/bounds | cmp - bounds.csv
const OFFSETS: [u128; 7] = [0, 2, 4, 5, 6, 7, 8];

fn product(x: u128) -> u128 {
    OFFSETS.iter().map(|a| x.saturating_sub(*a)).product()
}

// Compute each of the seven leave-one-out products directly.
fn slope(q: u128) -> u128 {
    OFFSETS
        .iter()
        .map(|a| {
            OFFSETS
                .iter()
                .filter(|b| *b != a)
                .map(|b| q - b)
                .product::<u128>()
        })
        .sum()
}

fn grid() -> usize {
    let mut count = 0;
    for q in 8u128..=64 {
        for h in q..=128 {
            let base = product(q) * h.pow(7);
            let b = q * slope(q) * h.pow(6);
            for f in 0..=2 * h {
                let credit = (base + b * f).saturating_sub(b * h);
                assert!(credit <= q.pow(7) * product(f));
                assert!(credit <= base + b * h);
                count += 1;
            }
        }
    }
    // At h=q, cancel the common seventh power first.
    let q = 420u128;
    for f in 0..=2 * q {
        let credit = (product(q) + slope(q) * f).saturating_sub(q * slope(q));
        assert!(credit <= product(f));
        assert!(credit <= product(q) + q * slope(q));
        count += 1;
    }
    count
}

struct Case {
    name: &'static str,
    q: u128,
    // All four quantities below use a common denominator.
    floor: u128,
    residual: u128,
    order: u128,
    den: u128,
    mean_k: u128,
    tail_k: u128,
    divisor: u128,
}

impl Case {
    fn check(&self, expected: u128) -> u128 {
        let k = self.mean_k;
        let num = (2 * k - 5040) * self.floor - self.residual;
        let inverse = (self.order * k * k).div_ceil(num);
        assert_eq!(inverse, expected);
        let k = self.tail_k;
        let cap = (product(self.q) + self.q * slope(self.q)) * self.den;
        let numerator =
            self.divisor * ((2 * k - 5040) * self.floor - self.residual) - k * k * self.order;
        let denominator = self.divisor * (2 * k - 5040) * cap;
        assert!(20 * numerator >= denominator);
        println!(
            "{},{},{},{},{},{},{},{}",
            self.name,
            self.q,
            self.mean_k,
            inverse,
            self.tail_k,
            self.divisor,
            numerator,
            denominator
        );
        num / (self.mean_k.pow(2) * self.den)
    }
}

fn main() {
    assert_eq!(grid(), 860078);
    println!("case,q,k_mean,inverse_ceiling,k_tail,divisor,tail_numerator,tail_denominator");
    // Measure all family quantities in units of (h/32)^7.
    let q = 32u128;
    let family = Case {
        name: "family",
        q,
        floor: 120 * product(q) - q * slope(q),
        residual: 120 * 229376 * q.pow(7),
        order: 150 * q.pow(7),
        den: 120,
        mean_k: 752470,
        tail_k: 1500000,
        divisor: 12500000,
    };
    family.check(3064938);
    let p = (1u128 << 61) - 1;
    let h = 420u128;
    let den = 1000000;
    // Divide before multiplying to keep the remainder product in u128.
    // Rounding this residual allowance up can only weaken the conclusion.
    let scale = 229376 * den;
    let total = h.pow(14);
    let residual = (total / (p - 1)) * scale + ((total % (p - 1)) * scale).div_ceil(p - 1);
    let fixture = Case {
        name: "P-61",
        q: h,
        floor: den * product(h) - 5 * slope(h),
        residual,
        order: den * (p + 12148001992),
        den,
        mean_k: 252665,
        tail_k: 430000,
        divisor: 800000,
    };
    assert_eq!(fixture.check(272873), 8450262998127);
    assert_eq!((p - 1).div_ceil(20), 115292150460684698);
    assert_eq!((p - 12148001992).div_ceil(fixture.divisor), 2882303746333);
}
