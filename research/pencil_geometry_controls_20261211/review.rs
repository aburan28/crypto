// Review recorded output using closed-form loci, without calling the producer.
use std::array;
use std::str::Lines;

type Cost = [i64; 4];

fn inverse(x: i64, p: i64) -> i64 {
    (1..p).find(|y| (x * y).rem_euclid(p) == 1).unwrap()
}

// Invert the point enumeration directly, including the two charts at infinity.
fn index([x, y, z]: [i64; 3], p: i64) -> i64 {
    if x != 0 {
        let r = inverse(x, p);
        1 + p + p * (y * r).rem_euclid(p) + (z * r).rem_euclid(p)
    } else if y != 0 {
        1 + (z * inverse(y, p)).rem_euclid(p)
    } else {
        assert_ne!(z, 0);
        0
    }
}

struct Case {
    family: &'static str,
    p: i64,
    degree: i64,
}

impl Case {
    fn base(&self) -> Vec<i64> {
        let p = self.p;
        let mut points = Vec::new();
        match self.family {
            "Mixed" => {
                points.push([0, 1, 0]);
                for x in 1..p {
                    if x * x * x % p == 1 {
                        points.push([x, x * x % p, 1]);
                    }
                }
            }
            "Hesse" => {
                for r in 1..p {
                    if r * r * r % p == p - 1 {
                        points.extend([[0, 1, r], [1, 0, r], [1, r, 0]]);
                    }
                }
            }
            _ => {
                let roots: Vec<_> = (1..p)
                    .filter(|x| x.pow(self.degree as u32) % p == 1)
                    .collect();
                for &x in &roots {
                    for &y in &roots {
                        points.push([x, y, 1]);
                    }
                }
            }
        }
        let mut indices: Vec<_> = points.into_iter().map(|a| index(a, p)).collect();
        indices.sort();
        indices
    }

    // Parameters are [1:t] followed by [0:1]. Each Hesse triangle
    // away from infinity has vertices [1:r:1/(rt)] with r³ = 1.
    fn singular(&self, [s, t]: [i64; 2]) -> Vec<i64> {
        let p = self.p;
        let mut points = Vec::new();
        match self.family {
            "Mixed" => {
                if s == 1 && t * t * t % p == 1 {
                    points.push([t, -2 * t * t, 1]);
                }
            }
            "Hesse" => {
                if s == 0 {
                    points.extend([[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
                } else if t * t * t % p == 1 {
                    for r in 1..p {
                        if r * r * r % p == 1 {
                            points.push([1, r, inverse(r * t, p)]);
                        }
                    }
                }
            }
            _ => {
                if s == 0 {
                    points.push([1, 0, 0]);
                }
                if t == 0 {
                    points.push([0, 1, 0]);
                }
                if s + t == p {
                    points.push([0, 0, 1]);
                }
            }
        }
        let mut indices: Vec<_> = points.into_iter().map(|a| index(a, p)).collect();
        indices.sort();
        indices
    }

    fn leading(&self, [s, t]: [i64; 2], shear: bool) -> [i64; 3] {
        let d = self.degree;
        match self.family {
            "Mixed" if (!shear && t == 0) || (shear && s + t == self.p) => [1, 1, 0],
            "Hesse" if s == 0 => {
                if shear {
                    [2, 0, 1]
                } else {
                    [1, 1, 1]
                }
            }
            "QuadraticDiagonal" | "CubicDiagonal" if shear && s + t == self.p => [d - 1, 1, 0],
            "QuadraticDiagonal" | "CubicDiagonal" if !shear && s == 0 => [0, d, 0],
            _ => [d, 0, 0],
        }
    }

    fn review_frame(&self, frame: &str, audit: &mut Lines, costs: &mut Lines) -> Cost {
        let p = self.p;
        let family = self.family;
        let shear = matches!(frame, "ambient" | "both");
        let rebased = matches!(frame, "basis" | "both");
        let base = self.base();
        let hilbert_base = if self.degree == 2 {
            [1, 3, 4, 4, 4, 4, 4]
        } else {
            [1, 3, 6, 8, 9, 9, 9]
        };
        let hilbert = if self.degree == 2 {
            [1, 3, 5, 7, 9, 11, 13]
        } else {
            [1, 3, 6, 9, 12, 15, 18]
        };
        assert_eq!(
            audit.next().unwrap(),
            format!("base\t{family}\t{p}\t{frame}\t{base:?}\t{hilbert_base:?}")
        );
        let mut count = 0;
        for old @ [s, t] in (0..p).map(|t| [1, t]).chain([[0, 1]]) {
            let new = if !rebased {
                old
            } else if s == t {
                [0, 1]
            } else {
                [1, t * inverse(s - t, p) % p]
            };
            let points = self.singular(old);
            if !points.is_empty() {
                count += 1;
            }
            let lead = self.leading(old, shear);
            let expected = format!("member\t{family}\t{p}\t{frame}\t{old:?}\t{new:?}\t{lead:?}\t{points:?}\t{hilbert:?}");
            assert_eq!(audit.next().unwrap(), expected);
        }
        let mut total = [0; 4];
        for phase in ["setup", "members", "incidence", "hilbert", "verify"] {
            let fields: Vec<_> = costs.next().unwrap().split(',').collect();
            assert_eq!(fields.len(), 10);
            assert_eq!(&fields[..4], &[family, &p.to_string(), frame, phase]);
            assert_eq!(fields[8], base.len().to_string());
            assert_eq!(fields[9], count.to_string());
            for (i, sum) in total.iter_mut().enumerate() {
                let value = fields[i + 4].parse::<i64>().unwrap();
                assert!(value >= 0);
                *sum += value;
            }
        }
        let [a, m, i, z] = total;
        println!(
            "{family},{p},{frame},{a},{m},{i},{z},{},{count}",
            base.len()
        );
        total
    }
}

fn main() {
    println!(
        "fixture,prime,frame,adds_subs,muls,inversions,zero_tests,base_points,singular_parameters"
    );
    let conics: &[(&str, &[i64])] = &[
        ("Mixed", &[5, 7, 11, 13]),
        ("QuadraticDiagonal", &[5, 7, 11, 13]),
    ];
    let cubics: &[(&str, &[i64])] = &[("CubicDiagonal", &[11, 13]), ("Hesse", &[5, 7])];
    for (degree, cases, tsv, csv) in [
        (
            2,
            conics,
            include_str!("conic.tsv"),
            include_str!("conic.csv"),
        ),
        (
            3,
            cubics,
            include_str!("cubic.tsv"),
            include_str!("cubic.csv"),
        ),
    ] {
        let mut audit = tsv.lines();
        let mut costs = csv.lines();
        assert_eq!(costs.next(),Some("fixture,prime,frame,phase,adds_subs,muls,inversions,zero_tests,base_points,singular_parameters"));
        for &(family, primes) in cases {
            for &p in primes {
                let case = Case { family, p, degree };
                let [original, ambient, basis, both] = ["original", "ambient", "basis", "both"]
                    .map(|frame| case.review_frame(frame, &mut audit, &mut costs));
                if family.ends_with("Diagonal") {
                    let delta = |a: Cost, b: Cost| -> Cost { array::from_fn(|j| a[j] - b[j]) };
                    let s = p + 1 + (degree + 1) * (degree + 2) / 2;
                    let n = p * p + p + 1;
                    let h = if degree == 2 { 588 } else { 398 };
                    let shared = h + 3 * case.base().len() as i64;
                    let saved = if degree == 2 { 6 } else { 0 };
                    assert_eq!(
                        delta(basis, original),
                        [s + 2 * n + shared, 2 * s + 7 * n + shared, p + 1, p + 2]
                    );
                    assert_eq!(
                        delta(both, ambient),
                        [s - saved, 2 * s - saved, p + 1, p + 2]
                    );
                }
            }
        }
        assert!(audit.next().is_none() && costs.next().is_none());
    }
}
