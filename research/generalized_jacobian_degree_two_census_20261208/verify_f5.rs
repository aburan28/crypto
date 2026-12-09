// A closed census for y^2 = x^3 + 2x + 1 over F_5.
// Polynomial coefficients are in ascending degree.
const CUBIC: [i32; 4] = [1, 2, 0, 1];
struct Witness {
    point: (i32, i32),
    a: [i32; 4],
    b: [i32; 3],
}

#[rustfmt::skip]
const WITNESSES: [Witness; 6] = [
    Witness { point: (0, 1), a: [1, 1, 1, 0], b: [4, 0, 1] },
    Witness { point: (0, 4), a: [4, 4, 4, 0], b: [4, 0, 1] },
    Witness { point: (1, 2), a: [0, 3, 1, 3], b: [2, 1, 1] },
    Witness { point: (1, 3), a: [0, 2, 4, 2], b: [2, 1, 1] },
    Witness { point: (3, 2), a: [4, 0, 4, 4], b: [2, 0, 1] },
    Witness { point: (3, 3), a: [1, 0, 1, 1], b: [2, 0, 1] },
];

fn product(left: &[i32], right: &[i32]) -> Vec<i32> {
    let mut result = vec![0; left.len() + right.len() - 1];
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            result[i + j] = (result[i + j] + a * b).rem_euclid(5);
        }
    }
    result
}

fn value(poly: &[i32], x: i32) -> i32 {
    poly.iter().rev().fold(0, |v, c| (v * x + c).rem_euclid(5))
}

impl Witness {
    fn check(&self) {
        let (x, y) = self.point;
        assert_eq!(self.b[2], 1); // x^2*y has pole order exactly 7.
        let a = value(&self.a, x);
        let b = value(&self.b, x);
        assert_eq!((a + b * y).rem_euclid(5), 0);
        assert_ne!((a - b * y).rem_euclid(5), 0);

        let a_squared = product(&self.a, &self.a);
        let cubic_b_squared = product(&CUBIC, &product(&self.b, &self.b));
        let expected = (0..7).fold(vec![4], |p, _| product(&p, &[-x, 1]));
        let norm: Vec<_> = cubic_b_squared
            .iter()
            .enumerate()
            .map(|(i, c)| (a_squared.get(i).copied().unwrap_or(0) - c).rem_euclid(5))
            .collect();
        assert_eq!(norm, expected);
    }
}

// Output columns are repeated rational, distinct rational, irreducible.
fn count_quadratic(counts: &mut [u32; 3], quadratic: &[i32; 3]) {
    assert_eq!(quadratic[2], 1);
    match (0..5).filter(|&x| value(quadratic, x) == 0).count() {
        0 => counts[2] += 1,
        1 => counts[0] += 1,
        2 => counts[1] += 1,
        _ => unreachable!("monic quadratic over a field"),
    }
}

fn main() {
    let mut points = Vec::new();
    let mut identity = [0; 3];
    for x in 0..5 {
        let vertical = [-value(&CUBIC, x), 0, 1]; // polynomial in y
        count_quadratic(&mut identity, &vertical);
        points.extend((0..5).filter(|&y| value(&vertical, y) == 0).map(|y| (x, y)));
    }
    assert_eq!(points, WITNESSES.each_ref().map(|w| w.point).to_vec());

    let mut jets = [[0; 3]; 5];
    for witness in &WITNESSES {
        witness.check();
        let (x, y) = witness.point;
        for slope in 0..5 {
            let intercept = (y - slope * x).rem_euclid(5);
            // Substitute the line into the cubic, then remove the known root x.
            let cubic = [
                (1 - intercept * intercept).rem_euclid(5),
                (2 - 2 * slope * intercept).rem_euclid(5),
                (-slope * slope).rem_euclid(5),
                1,
            ];
            let linear = (cubic[2] + x).rem_euclid(5);
            let residual = [(cubic[1] + x * linear).rem_euclid(5), linear, 1];
            assert_eq!(product(&[-x, 1], &residual), cubic);
            let jet = (-7 * slope - witness.a[3]).rem_euclid(5) as usize;
            count_quadratic(&mut jets[jet], &residual);
        }
    }
    assert_eq!(
        jets,
        [[2, 0, 4], [1, 3, 2], [1, 3, 2], [1, 3, 2], [1, 3, 2]]
    );
    assert_eq!(identity, [0, 3, 2]);
    println!("population\trepeated\tdistinct\tirreducible");
    for (index, [repeated, distinct, irreducible]) in jets.iter().enumerate() {
        println!("jet-{index}\t{repeated}\t{distinct}\t{irreducible}");
    }
    let [repeated, distinct, irreducible] = identity;
    println!("identity\t{repeated}\t{distinct}\t{irreducible}");
}
