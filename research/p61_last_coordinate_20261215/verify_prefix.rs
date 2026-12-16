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

// Build the complete three-label prefix in X,Z and only then shift X.
fn check(p: i64, t: [i64; 4]) {
    let mut f = vec![vec![1], vec![0, p - t[0]]];
    for &v in &t[1..3] {
        let all = (1 << (f.len() + 1)) - 1;
        f = minor(p, &f, &quadratic(p, v), 0, all);
    }
    assert_eq!(f.len(), 5);
    let mut binom = [[0i64; 5]; 5];
    for i in 0..5 {
        binom[i][0] = 1;
        for j in 1..=i {
            binom[i][j] = binom[i - 1][j - 1] + binom[i - 1][j];
        }
    }
    for k in 0..=4 {
        let mut h = vec![];
        for (j, a) in f.iter().enumerate().take(5 - k) {
            let d = 4 - j;
            let mut factor = vec![0; d - k];
            factor.push(binom[d][k] * t[3].pow((d - k) as u32));
            add_product(p, &mut h, a, &factor, 1);
        }
        if !h.is_empty() {
            println!(
                "{},{}",
                k,
                h.iter().map(i64::to_string).collect::<Vec<_>>().join(" ")
            );
            return;
        }
    }
    panic!("vanishing form");
}
fn main() {
    check(7, [1, 2, 1, 2]);
    check(101, [1, 4, 2, 3]);
    check(101, [1, 2, 1, 2]);
    check(19, [1, 2, 3, 5]);
    check(59, [1, 4, 2, 3]);
    check(101, [1, 1, 2, 3]);
}
