// Compact summaries of fully regenerated cuts and phase expansions.
include!("field.rs");
use std::fmt::Display;

fn emit(name: &str, which: &str, key: impl Display, value: impl Display) {
    println!("{name},{which},{key},{value}");
}
fn overlaps(name: &str, t: &[F]) {
    let mut diff = vec![];
    let mut ratio = vec![];
    let mut sign = 0;
    for &x in t {
        let inv = power(x, P - 2);
        assert_eq!(mul(x, inv), 1);
        for &y in t {
            if x == y {
                continue;
            }
            diff.push(sub(y, x));
            if y == P - x {
                sign += 1;
            } else {
                ratio.push(mul(y, inv))
            }
        }
    }
    emit(name, "ratio", "negative_one", sign);
    for (key, mut a) in [("difference", diff), ("ratio", ratio)] {
        a.sort_unstable();
        let mut counts = std::collections::BTreeMap::new();
        for entry in a.chunk_by(|x, y| x == y) {
            *counts.entry(entry.len()).or_insert(0usize) += 1;
        }
        assert_eq!(counts.iter().map(|(k, v)| k * v).sum::<usize>(), a.len());
        for (size, number) in counts {
            emit(name, key, size, number)
        }
    }
}
// Use 1, D_1,...,D_1023 as the basis. D_0 is 2 in the recurrence.
fn phase(t: &[F], name: &str, values: &[F]) {
    let n = t.len();
    let mut coeff = vec![0; n];
    for (&x, &y) in t.iter().zip(values) {
        coeff[0] = add(coeff[0], y);
        let (mut a, mut b) = (2, x);
        for v in &mut coeff[1..] {
            *v = add(*v, mul(b, y));
            (a, b) = (b, sub(mul(x, b), a));
        }
        assert_eq!(b, 0);
    }
    let inv = power(2 * n as F, P - 2);
    coeff[0] = add(coeff[0], coeff[0]);
    for v in &mut coeff {
        *v = mul(*v, inv)
    }
    // Evaluate the expansion by a backward recurrence, without the forward table.
    for (&x, &y) in t.iter().zip(values) {
        let (mut b, mut c) = (0, 0);
        for &z in coeff[1..].iter().rev() {
            (b, c) = (add(z, sub(mul(x, b), c)), b);
        }
        assert_eq!(add(coeff[0], sub(mul(x, b), add(c, c))), y);
    }
    let constant = usize::from(coeff[0] != 0);
    let nonzero = coeff.iter().filter(|&&x| x != 0).count();
    let d = coeff.iter().rposition(|&x| x != 0).unwrap();
    emit(name, "basis", "nonzero", nonzero);
    if n - nonzero == 1 {
        emit(
            name,
            "basis",
            "missing",
            coeff.iter().position(|&v| v == 0).unwrap(),
        );
    }
    emit(name, "basis", "degree", d);
    emit(name, "basis", "leading", coeff[d]);
    emit(name, "basis", "shift_rank", 2 * nonzero - constant);
}
fn cuts(path: &str) {
    let input = std::fs::read_to_string(path).unwrap();
    let mut it = input.lines();
    assert_eq!(it.next(), Some("r,cut,x,rhs,mask,masked"));
    let mut sizes = [0usize; 6];
    let mut balanced = 0;
    for r in (1..1024).step_by(2) {
        for cut in 1usize..512 {
            let bits = cut.count_ones() as usize;
            let k = bits.min(10 - bits);
            if k != 5 && r != 1 {
                continue;
            }
            let row: Vec<usize> = it
                .next()
                .unwrap()
                .split(',')
                .map(|v| v.parse().unwrap())
                .collect();
            let rank = 1usize << k;
            let (x, y) = if r == 1 { (2, rank.min(3)) } else { (0, 0) };
            assert_eq!(row, [r, cut, x, y, rank, rank]);
            if r == 1 {
                sizes[k] += 1;
            }
            if k == 5 {
                balanced += 1;
            }
        }
    }
    assert_eq!(it.next(), None);
    assert_eq!(sizes, [0, 10, 45, 120, 210, 126]);
    assert_eq!(balanced, 64512);
    for (k, v) in sizes.iter().enumerate().skip(1) {
        emit("torus", "cuts_of_size", k, v)
    }
    emit("all", "balanced", "maximal", balanced);
}
fn anchor(a: &str, b: &str, x: &[F]) {
    let c = *x.iter().find(|&&v| lifts(v) && !lifts(P - v)).unwrap();
    let csv = |path: &str| {
        std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| l.split(',').map(|s| s.to_owned()).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    let u = csv(a);
    let v = csv(b);
    assert_eq!((u.len(), v.len()), (4, 4));
    for i in 0..4 {
        assert_eq!(u[i][2..6], v[i][2..6]);
        assert_eq!(u[i][6..8], v[i][8..10]);
        if i < 3 {
            assert_eq!(u[i][10], v[i][12]);
            assert_eq!(u[i][10], ["1", "20664", "0"][i]);
        } else {
            assert_eq!(u[i][1], v[i][1]);
            assert_eq!(u[i][1], c.to_string());
            assert_eq!(u[i][2], (P - c).to_string());
            assert_eq!(u[i][8..10], ["0", "0"]);
            assert_eq!(v[i][10..12], ["0", "0"]);
            let q = u[i][6].parse::<F>().unwrap() + u[i][7].parse::<F>().unwrap();
            emit("anchor", "both", "visits_per_scan", q);
        }
    }
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 4);
    let t = roots();
    let l: Vec<F> = t.iter().copied().filter(|&x| lifts(x)).collect();
    println!("table,quantity,index,value");
    anchor(&args[1], &args[2], &t);
    cuts(&args[3]);
    overlaps("all", &t);
    overlaps("lifting", &l);
    let rhs: Vec<_> = t
        .iter()
        .map(|&x| add(mul(x, sub(mul(x, x), 3)), 0x54aa66b458b77ec))
        .collect();
    let w: Vec<_> = t.iter().map(|&x| F::from(lifts(x))).collect();
    let masked: Vec<_> = t.iter().zip(&w).map(|(&x, &y)| mul(x, y)).collect();
    for (name, values) in [
        ("root", &t),
        ("rhs", &rhs),
        ("mask", &w),
        ("masked", &masked),
    ] {
        phase(&t, name, values);
    }
}
