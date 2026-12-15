use std::fmt;

type Point = [u32; 3];
type Monomial = [usize; 3];
type Form = Vec<u32>;

#[derive(Default)]
struct Counts {
    adds: u64,
    muls: u64,
    inversions: u64,
    zero_tests: u64,
}

impl fmt::Display for Counts {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            out,
            "{},{},{},{}",
            self.adds, self.muls, self.inversions, self.zero_tests
        )
    }
}

struct Field {
    p: u32,
    counts: Counts,
}

impl Field {
    fn new(p: u32) -> Self {
        Self {
            p,
            counts: Counts::default(),
        }
    }

    fn add(&mut self, a: u32, b: u32) -> u32 {
        self.counts.adds += 1;
        (a + b) % self.p
    }

    fn sub(&mut self, a: u32, b: u32) -> u32 {
        self.counts.adds += 1;
        (a + self.p - b) % self.p
    }

    fn mul(&mut self, a: u32, b: u32) -> u32 {
        self.counts.muls += 1;
        a * b % self.p
    }

    fn zero(&mut self, a: u32) -> bool {
        self.counts.zero_tests += 1;
        a == 0
    }

    // Price inversion as a field primitive, separate from routed multiplications.
    fn inv(&mut self, a: u32) -> u32 {
        self.counts.inversions += 1;
        (1..self.p)
            .find(|b| a * b % self.p == 1)
            .expect("nonzero pivot")
    }

    fn normalize<const N: usize>(&mut self, mut coords: [u32; N]) -> [u32; N] {
        let pivot = coords
            .iter()
            .copied()
            .find(|&x| !self.zero(x))
            .expect("projective point");
        let scale = self.inv(pivot);
        for x in &mut coords {
            *x = self.mul(*x, scale);
        }
        coords
    }
}

fn monomials(d: usize) -> Vec<Monomial> {
    (0..=d)
        .rev()
        .flat_map(|x| (0..=d - x).rev().map(move |y| [x, y, d - x - y]))
        .collect()
}

fn points(p: u32) -> Vec<Point> {
    let mut out = vec![[0, 0, 1]];
    out.extend((0..p).map(|z| [0, 1, z]));
    out.extend((0..p).flat_map(|y| (0..p).map(move |z| [1, y, z])));
    out
}

fn position(terms: &[Monomial], term: Monomial) -> usize {
    terms
        .iter()
        .position(|&m| m == term)
        .expect("homogeneous monomial")
}

#[derive(Clone, Copy, Debug)]
enum Family {
    Mixed,
    QuadraticDiagonal,
    CubicDiagonal,
    Hesse,
}

impl Family {
    fn degree(self) -> usize {
        match self {
            Self::Mixed | Self::QuadraticDiagonal => 2,
            Self::CubicDiagonal | Self::Hesse => 3,
        }
    }

    fn basis(self, p: u32, terms: &[Monomial]) -> [Form; 2] {
        let d = self.degree();
        let x = [d, 0, 0];
        let y = [0, d, 0];
        let z = [0, 0, d];
        let entries = match self {
            Self::Mixed => [
                vec![([1, 1, 0], 1), (z, p - 1)],
                vec![(x, 1), ([0, 1, 1], p - 1)],
            ],
            Self::QuadraticDiagonal | Self::CubicDiagonal => {
                [vec![(x, 1), (z, p - 1)], vec![(y, 1), (z, p - 1)]]
            }
            Self::Hesse => [vec![(x, 1), (y, 1), (z, 1)], vec![([1, 1, 1], p - 3)]],
        };
        entries.map(|entries| {
            let mut form = vec![0; terms.len()];
            for (term, coefficient) in entries {
                form[position(terms, term)] = coefficient;
            }
            form
        })
    }

    fn expected(self, f: &mut Field, [s, t]: [u32; 2], shear: bool) -> (bool, Monomial) {
        let d = self.degree();
        let leading = [d, 0, 0];
        match self {
            Self::Mixed => {
                let s2 = f.mul(s, s);
                let t2 = f.mul(t, t);
                let s3 = f.mul(s2, s);
                let t3 = f.mul(t2, t);
                let singular = s3 == t3;
                let coefficient = if shear { f.add(s, t) } else { t };
                (
                    singular,
                    if f.zero(coefficient) {
                        [1, 1, 0]
                    } else {
                        leading
                    },
                )
            }
            Self::QuadraticDiagonal | Self::CubicDiagonal => {
                let sum = f.add(s, t);
                let prod = f.mul(s, t);
                let discriminant = f.mul(prod, sum);
                let coefficient = if shear { sum } else { s };
                let exception = if shear { [d - 1, 1, 0] } else { [0, d, 0] };
                (
                    f.zero(discriminant),
                    if f.zero(coefficient) {
                        exception
                    } else {
                        leading
                    },
                )
            }
            Self::Hesse => {
                let s2 = f.mul(s, s);
                let t2 = f.mul(t, t);
                let s3 = f.mul(s2, s);
                let t3 = f.mul(t2, t);
                let at_infinity = f.zero(s);
                let exception = if shear { [2, 0, 1] } else { [1, 1, 1] };
                (
                    at_infinity || s3 == t3,
                    if at_infinity { exception } else { leading },
                )
            }
        }
    }

    fn base_count(self, p: u32) -> usize {
        let roots: usize = if p % 3 == 1 { 3 } else { 1 };
        match self {
            Self::Mixed => 1 + roots,
            Self::QuadraticDiagonal => 4,
            Self::CubicDiagonal => roots * roots,
            Self::Hesse => 3 * roots,
        }
    }
}

fn shear(f: &mut Field, terms: &[Monomial], form: &[u32]) -> Form {
    const BINOMIAL: [[u32; 4]; 4] = [[1, 0, 0, 0], [1, 1, 0, 0], [1, 2, 1, 0], [1, 3, 3, 1]];
    let mut out = vec![0; form.len()];
    for (&[x, y, z], &coefficient) in terms.iter().zip(form) {
        if !f.zero(coefficient) {
            for j in 0..=y {
                let index = position(terms, [x + y - j, j, z]);
                let component = f.mul(coefficient, BINOMIAL[y][j]);
                out[index] = f.add(out[index], component);
            }
        }
    }
    out
}

fn member(f: &mut Field, basis: &[Form; 2], [s, t]: [u32; 2]) -> Form {
    basis[0]
        .iter()
        .zip(&basis[1])
        .map(|(&a, &b)| {
            let a = f.mul(s, a);
            let b = f.mul(t, b);
            f.add(a, b)
        })
        .collect()
}

fn jet(f: &mut Field, terms: &[Monomial], form: &[u32], p: Point) -> [u32; 4] {
    let mut out = [0; 4];
    let mut powers = [[1; 4]; 3];
    let d = terms[0].iter().sum();
    for axis in 0..3 {
        powers[axis][1] = p[axis];
        for exponent in 2..=d {
            powers[axis][exponent] = f.mul(powers[axis][exponent - 1], p[axis]);
        }
    }
    for (&term, &c) in terms.iter().zip(form) {
        if f.zero(c) {
            continue;
        }
        for (slot, total) in out.iter_mut().enumerate() {
            let mut exponents = term;
            let mut summand = c;
            if slot > 0 {
                let axis = slot - 1;
                let exponent = exponents[axis];
                if exponent == 0 {
                    continue;
                }
                exponents[axis] -= 1;
                summand = f.mul(summand, exponent as u32);
            }
            for axis in 0..3 {
                summand = f.mul(summand, powers[axis][exponents[axis]]);
            }
            *total = f.add(*total, summand);
        }
    }
    out
}

fn rank(f: &mut Field, rows: Vec<Form>, width: usize) -> usize {
    let mut pivots: Vec<Option<Form>> = vec![None; width];
    for mut row in rows {
        for column in 0..width {
            let entry = row[column];
            if f.zero(entry) {
                continue;
            }
            if let Some(pivot) = &pivots[column] {
                for j in column..width {
                    let product = f.mul(entry, pivot[j]);
                    row[j] = f.sub(row[j], product);
                }
            } else {
                let inv = f.inv(entry);
                for value in &mut row[column..] {
                    *value = f.mul(*value, inv);
                }
                pivots[column] = Some(row);
                break;
            }
        }
    }
    pivots.iter().flatten().count()
}

fn hilbert(f: &mut Field, terms: &[Monomial], forms: &[Form], degree: usize) -> Vec<usize> {
    (0..=6)
        .map(|d| {
            let target = monomials(d);
            let mut rows = Vec::new();
            if d >= degree {
                for form in forms {
                    for [a, b, c] in monomials(d - degree) {
                        let mut row = vec![0; target.len()];
                        for (&[x, y, z], &coefficient) in terms.iter().zip(form) {
                            row[position(&target, [x + a, y + b, z + c])] = coefficient;
                        }
                        rows.push(row);
                    }
                }
            }
            target.len() - rank(f, rows, target.len())
        })
        .collect()
}

#[derive(Debug, PartialEq, Eq)]
struct Incidence {
    base: Vec<usize>,
    singular: Vec<Vec<usize>>,
    hilbert_base: Vec<usize>,
    hilbert_fibers: Vec<Vec<usize>>,
}

fn run_arm(family: Family, p: u32, ambient: bool, rebase: bool) -> Incidence {
    let frame = match (ambient, rebase) {
        (false, false) => "original",
        (true, false) => "ambient",
        (false, true) => "basis",
        (true, true) => "both",
    };
    let degree = family.degree();
    let terms = monomials(degree);
    let mut setup = Field::new(p);
    let mut basis = family.basis(p, &terms);
    if ambient {
        basis = basis.map(|form| shear(&mut setup, &terms, &form));
    }
    if rebase {
        basis[1] = member(&mut setup, &basis, [1, 1]);
    }
    let pts: Vec<_> = points(p)
        .into_iter()
        .map(|[x, y, z]| {
            if ambient {
                let y = setup.sub(y, x);
                setup.normalize([x, y, z])
            } else {
                [x, y, z]
            }
        })
        .collect();
    let params: Vec<_> = (0..p).map(|t| [1, t]).chain([[0, 1]]).collect();

    let mut build = Field::new(p);
    let mut incidence = Field::new(p);
    let mut hilbert_cost = Field::new(p);
    let mut verify = Field::new(p);
    let mut base = Vec::new();
    let mut singular = Vec::new();
    let mut hilbert_fibers = Vec::new();

    for (index, &point) in pts.iter().enumerate() {
        let a = jet(&mut incidence, &terms, &basis[0], point);
        let b = jet(&mut incidence, &terms, &basis[1], point);
        let a_zero = incidence.zero(a[0]);
        let b_zero = incidence.zero(b[0]);
        if a_zero && b_zero {
            assert_eq!(
                rank(&mut verify, vec![a[1..].to_vec(), b[1..].to_vec()], 3),
                2
            );
            base.push(index);
        }
    }
    let hilbert_base = hilbert(&mut hilbert_cost, &terms, &basis, degree);
    let expected_base = if degree == 2 {
        [1, 3, 4, 4, 4, 4, 4]
    } else {
        [1, 3, 6, 8, 9, 9, 9]
    };
    eprintln!("base\t{family:?}\t{p}\t{frame}\t{base:?}\t{hilbert_base:?}");
    assert_eq!(base.len(), family.base_count(p), "{family:?} F_{p} {frame}");
    assert_eq!(hilbert_base, expected_base, "{family:?} F_{p} {frame}");

    for old_parameter @ [s, t] in params {
        let parameter = if rebase {
            let u = setup.sub(s, t);
            setup.normalize([u, t])
        } else {
            old_parameter
        };
        let form = member(&mut build, &basis, parameter);
        let leading = terms
            .iter()
            .zip(&form)
            .find(|(_, c)| !incidence.zero(**c))
            .unwrap()
            .0;
        let singular_points: Vec<_> = pts
            .iter()
            .enumerate()
            .filter_map(|(index, &point)| {
                let evaluations = jet(&mut incidence, &terms, &form, point);
                evaluations
                    .into_iter()
                    .all(|entry| incidence.zero(entry))
                    .then_some(index)
            })
            .collect();
        let expected = family.expected(&mut verify, old_parameter, ambient);
        let dimensions = hilbert(&mut hilbert_cost, &terms, &[form], degree);
        let expected_dims = if degree == 2 {
            [1, 3, 5, 7, 9, 11, 13]
        } else {
            [1, 3, 6, 9, 12, 15, 18]
        };
        eprintln!(
            "member\t{family:?}\t{p}\t{frame}\t{old_parameter:?}\t{parameter:?}\t{leading:?}\t{singular_points:?}\t{dimensions:?}"
        );
        assert_eq!(
            (!singular_points.is_empty(), *leading),
            expected,
            "{family:?} F_{p} parameter {old_parameter:?} in {frame}"
        );
        assert_eq!(
            dimensions, expected_dims,
            "{family:?} F_{p} parameter {old_parameter:?} in {frame}"
        );
        singular.push(singular_points);
        hilbert_fibers.push(dimensions);
    }

    let num_singular = singular.iter().filter(|s| !s.is_empty()).count();
    for (phase, counts) in [
        ("setup", setup.counts),
        ("members", build.counts),
        ("incidence", incidence.counts),
        ("hilbert", hilbert_cost.counts),
        ("verify", verify.counts),
    ] {
        println!(
            "{family:?},{p},{frame},{phase},{counts},{},{num_singular}",
            base.len()
        );
    }
    Incidence {
        base,
        singular,
        hilbert_base,
        hilbert_fibers,
    }
}

fn main() {
    let mode = std::env::args().nth(1).expect("specify conic or cubic");
    let fixtures: &[(Family, &[u32])] = match mode.as_str() {
        "conic" => &[
            (Family::Mixed, &[5, 7, 11, 13]),
            (Family::QuadraticDiagonal, &[5, 7, 11, 13]),
        ],
        "cubic" => &[(Family::CubicDiagonal, &[11, 13]), (Family::Hesse, &[5, 7])],
        _ => panic!("specify conic or cubic"),
    };
    println!("fixture,prime,frame,phase,adds_subs,muls,inversions,zero_tests,base_points,singular_parameters");
    for &(family, primes) in fixtures {
        for &p in primes {
            let reference = run_arm(family, p, false, false);
            for (ambient, rebase) in [(true, false), (false, true), (true, true)] {
                assert_eq!(
                    run_arm(family, p, ambient, rebase), reference,
                    "paired incidence or Hilbert mismatch for {family:?} F_{p}, ambient={ambient}, rebase={rebase}"
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rank_handles_dependent_rows_and_charges_elimination() {
        let mut f = Field::new(5);
        let rows = vec![vec![2, 3], vec![4, 1], vec![0, 1]];
        assert_eq!(rank(&mut f, rows, 2), 2);
        assert_eq!(
            (f.counts.adds, f.counts.muls, f.counts.inversions),
            (2, 5, 2)
        );
    }

    #[test]
    fn normalize_preserves_projective_point() {
        let mut f = Field::new(7);
        assert_eq!(f.normalize([0, 3, 5]), [0, 1, 4]);
        assert_eq!(
            (f.counts.muls, f.counts.inversions, f.counts.zero_tests),
            (3, 1, 2)
        );
    }
}
