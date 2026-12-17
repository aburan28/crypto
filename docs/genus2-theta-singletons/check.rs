//! Standalone finite checks for the argument in README.md.
//! Coefficients are in increasing order. Only the five listed primes occur.

fn monic(mut code: u32, degree: usize, p: u32) -> Vec<u32> {
    let mut f = Vec::with_capacity(degree + 1);
    for _ in 0..degree {
        f.push(code % p);
        code /= p;
    }
    assert_eq!(code, 0);
    f.push(1);
    f
}

fn trim(f: &mut Vec<u32>) {
    while f.last() == Some(&0) {
        f.pop();
    }
}

fn squarefree(f: &[u32], p: u32) -> bool {
    let mut a = f.to_vec();
    let mut b: Vec<_> = (1..f.len()).map(|i| i as u32 * f[i] % p).collect();
    trim(&mut b);
    while let Some(&lead) = b.last() {
        let inverse = (1..p).find(|v| v * lead % p == 1).unwrap();
        while a.len() >= b.len() {
            let offset = a.len() - b.len();
            let factor = a.last().unwrap() * inverse % p;
            for (c, d) in a[offset..].iter_mut().zip(&b) {
                *c = (*c + p - factor * d % p) % p;
            }
            trim(&mut a);
        }
        (a, b) = (b, a);
    }
    a.len() == 1
}

// Cross-check the gcd on every model. A repeated irreducible factor in a
// quintic has degree at most two. Mark every monic product d^2 h.
fn multiply(f: &[u32], g: &[u32], p: u32) -> Vec<u32> {
    let mut product = vec![0; f.len() + g.len() - 1];
    for (i, a) in f.iter().enumerate() {
        for (j, b) in g.iter().enumerate() {
            product[i + j] = (product[i + j] + a * b) % p;
        }
    }
    product
}

fn repeated(p: u32) -> Vec<bool> {
    let mut marked = vec![false; p.pow(5) as usize];
    for degree in [1u32, 2] {
        for i in 0..p.pow(degree) {
            let d = monic(i, degree as usize, p);
            let dd = multiply(&d, &d, p);
            for j in 0..p.pow(5 - 2 * degree) {
                let h = monic(j, (5 - 2 * degree) as usize, p);
                let f = multiply(&dd, &h, p);
                let index = f[..5].iter().rev().fold(0, |v, c| v * p + c);
                marked[index as usize] = true;
            }
        }
    }
    marked
}

#[test]
fn all_models() {
    for (p, expected, witness) in [
        (3u32, 9, Some([2, 2, 0, 0, 0, 1])),
        (5, 32, Some([2, 4, 0, 0, 0, 1])),
        (7, 42, Some([5, 5, 5, 1, 0, 1])),
        (11, 11, Some([7, 0, 0, 0, 0, 1])),
        (13, 0, None),
    ] {
        let marked = repeated(p);
        let mut roots = vec![0u32; p as usize];
        for y in 0..p {
            roots[(y * y % p) as usize] += 1;
        }
        let mut smooth = 0;
        let mut one = 0;
        let mut first = None;
        for code in 0..p.pow(5) {
            let f = monic(code, 5, p);
            let good = squarefree(&f, p);
            assert_eq!(good, !marked[code as usize], "p={p}, f={f:?}");
            if !good {
                continue;
            }
            smooth += 1;
            let mut n = 1; // unique point at infinity
            let mut affine = 0;
            for x in 0..p {
                let v = f.iter().rev().fold(0, |v, c| (v * x + c) % p);
                n += roots[v as usize];
                // Count every affine point by direct substitution as a second check.
                let rhs =
                    (x.pow(5) + f[4] * x.pow(4) + f[3] * x.pow(3) + f[2] * x * x + f[1] * x + f[0])
                        % p;
                affine += (0..p).filter(|y| y * y % p == rhs).count() as u32;
            }
            assert_eq!(n, 1 + affine, "p={p}, f={f:?}");
            if n == 1 {
                one += 1;
                first.get_or_insert(code);
            }
        }
        assert_eq!(smooth, p.pow(5) - p.pow(4));
        assert_eq!(one, expected);
        let example = first.map(|code| monic(code, 5, p));
        assert_eq!(example.as_deref(), witness.as_ref().map(|a| a.as_slice()));
        println!(
            "p={p} total={} smooth={smooth} one={one} first={:?}",
            p.pow(5),
            example
        );
    }
}
