//! The two four-label polynomial controls from PLAN.md.
//! No inputs, point arithmetic, external crates or random choices.
//! Coefficients ascend in s. An empty vector represents the zero polynomial.
type Poly = Vec<i64>;
// Entry j multiplies X^(d-j) Z^j. Preserve length d+1, including zero entries.
type Form = Vec<Poly>;

fn trim(a: &mut Poly) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

// Accumulate a signed convolution. All primes here are at most 101.
fn add_product(p: i64, out: &mut Poly, a: &[i64], b: &[i64], sign: i64) {
    if a.is_empty() || b.is_empty() {
        return;
    }
    out.resize(out.len().max(a.len() + b.len() - 1), 0);
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = (out[i + j] + sign * x * y).rem_euclid(p);
        }
    }
    trim(out);
}

fn monic(p: i64, mut a: Poly) -> Poly {
    if let Some(&lead) = a.last() {
        let inverse = (1..p).find(|k| k * lead % p == 1).unwrap();
        for x in &mut a {
            *x = *x * inverse % p;
        }
    }
    a
}

fn gcd(p: i64, mut a: Poly, mut b: Poly) -> Poly {
    while !b.is_empty() {
        b = monic(p, b);
        while a.len() >= b.len() {
            let shift = a.len() - b.len();
            let lead = *a.last().unwrap();
            for (j, x) in b.iter().enumerate() {
                a[shift + j] = (a[shift + j] - lead * x).rem_euclid(p);
            }
            trim(&mut a);
        }
        std::mem::swap(&mut a, &mut b);
    }
    monic(p, a)
}

fn derivative(p: i64, a: &[i64]) -> Poly {
    let mut d: Poly = a
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, x)| i as i64 * x % p)
        .collect();
    trim(&mut d);
    d
}

// K as three binary forms in X,Z, respectively multiplying U², UV, V².
// y=t*s, A=B=1. The old variable is homogeneous (U:V).
fn quadratic(p: i64, t: i64) -> [Form; 3] {
    let mut k = [
        vec![vec![1], vec![0, -2 * t], vec![0, 0, t * t]],
        vec![vec![0, -2 * t], vec![-2, 0, -2 * t * t], vec![-4, -2 * t]],
        vec![vec![0, 0, t * t], vec![-4, -2 * t], vec![1, -4 * t]],
    ];
    for a in k.iter_mut().flatten() {
        for x in a.iter_mut() {
            *x = x.rem_euclid(p);
        }
        trim(a);
    }
    k
}

// Laplace expansion by rows. The first two rows shift F, the remaining
// d rows shift K. A column mask selects a minor, including zero entries
// where a shift extends outside the corresponding form.
fn minor(p: i64, f: &Form, k: &[Form; 3], row: usize, cols: u32) -> Form {
    if cols == 0 {
        return vec![vec![1]];
    }
    let quadratic_rows = f.len() + 1 - row.max(2);
    let mut out = vec![vec![]; 2 * quadratic_rows + 1];
    let mut mask = cols;
    let mut sign = 1;
    while mask != 0 {
        let col = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        let entry = if row < 2 {
            col.checked_sub(row)
                .and_then(|j| f.get(j))
                .map(std::slice::from_ref)
        } else {
            col.checked_sub(row - 2)
                .and_then(|j| k.get(j))
                .map(Vec::as_slice)
        };
        if let Some(a) = entry.filter(|a| a.iter().any(|c| !c.is_empty())) {
            let rest = minor(p, f, k, row + 1, cols ^ (1 << col));
            for (i, x) in a.iter().enumerate() {
                for (j, y) in rest.iter().enumerate() {
                    add_product(p, &mut out[i + j], x, y, sign);
                }
            }
        }
        sign = -sign;
    }
    out
}

fn full(p: i64, labels: [i64; 4]) -> Form {
    let mut f = vec![vec![1], vec![0, p - labels[0]]];
    for (i, &t) in labels.iter().enumerate() {
        if i > 0 {
            let cols = (1 << (f.len() + 1)) - 1;
            f = minor(p, &f, &quadratic(p, t), 0, cols);
        }
        // The gcd tests every finite parameter over the algebraic closure.
        // Attaining the exact parameter degree tests the fiber at infinity.
        assert_eq!(f.len(), (1 << i) + 1);
        assert_eq!(
            f.iter().cloned().reduce(|a, b| gcd(p, a, b)).unwrap(),
            vec![1]
        );
        assert_eq!(f.iter().map(Vec::len).max(), Some((i + 1) * (1 << i) + 1));
    }
    f
}

fn orders(p: i64, f: &Form) -> [usize; 5] {
    let j = f.iter().position(|a| !a.is_empty()).unwrap();
    let c = &f[j];
    let zero = c.iter().position(|&x| x != 0).unwrap();
    let infinity = f.iter().map(Vec::len).max().unwrap() - c.len();
    let ext = monic(p, c[zero..].to_vec());
    // Verify the exterior is exactly a square and its square root is
    // squarefree. This also checks for hidden higher multiplicities.
    let root = gcd(p, ext.clone(), derivative(p, &ext));
    assert_eq!(gcd(p, root.clone(), derivative(p, &root)), vec![1]);
    let mut square = vec![];
    add_product(p, &mut square, &root, &root, 1);
    assert_eq!(square, ext);
    [j, zero, infinity, ext.len() - 1, root.len() - 1]
}

fn main() {
    println!("case,p,z_power,s_degree,ord_zero,ord_infinity,exterior_degree,distinct_exterior_roots,coefficients_by_z_then_s");
    for (name, p, labels, expected) in [
        ("mixed", 7, [1, 2, 1, 2], [2, 2, 6, 24, 12]),
        ("distinct", 101, [1, 4, 2, 3], [0, 8, 8, 16, 8]),
    ] {
        let f = full(p, labels);
        let [j, z, i, e, roots] = orders(p, &f);
        assert_eq!([j, z, i, e, roots], expected);
        assert_eq!(f[0].is_empty(), name == "mixed");
        // One bar per boundary between Z powers. An empty polynomial is 0.
        let encoded = f
            .iter()
            .map(|a| {
                if a.is_empty() {
                    "0".into()
                } else {
                    a.iter().map(i64::to_string).collect::<Vec<_>>().join(" ")
                }
            })
            .collect::<Vec<_>>()
            .join("|");
        println!(
            "{name},{p},{j},{},{z},{i},{e},{roots},{encoded}",
            f[j].len() - 1
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn premature_evaluation_erases_the_mixed_control() {
        let f = full(7, [1, 2, 1, 2]);
        assert_eq!(orders(7, &f), [2, 2, 6, 24, 12]);
        assert!(f[0].is_empty() && f[1].is_empty());
        assert!(!f[2].is_empty());
    }

    #[test]
    fn all_orders_have_the_same_form() {
        fn permute(p: i64, mut labels: [i64; 4], start: usize, reference: &Form) {
            if start == 4 {
                assert_eq!(&full(p, labels), reference);
            }
            for j in start..4 {
                labels.swap(j, start);
                permute(p, labels, start + 1, reference);
                labels.swap(j, start);
            }
        }
        for (p, labels) in [(7, [1, 2, 1, 2]), (101, [1, 4, 2, 3])] {
            permute(p, labels, 0, &full(p, labels));
        }
    }
}
