// Synthetic 40-bit control only. Replay substitutes this visitor and 256
// suffixes into the production folds. The Point type and field operators
// here are only used for storing words and checking the field arithmetic.
fn visit(a: &[Point], worker: usize, mut op: impl FnMut(u64)) -> u64 {
    let mut count = 0;
    for j in (worker..a.len()).step_by(WORKERS) {
        op(a[j].x);
        count += 1;
    }
    count
}
fn main() {
    let mask = (1u64 << 40) - 1;
    let base = 0x3344556677u64;
    let mut left = vec![base, base, mask, 0];
    let mut right = vec![base, base, base, mask, 0];
    for i in 0..40 {
        left.push(base ^ (1u64 << i));
        right.push(mask ^ (1u64 << i));
    }
    let n = left.len() * right.len();
    let list: Vec<_> = right.iter().map(|&x| Point { x, y: 0 }).collect();
    let idx = Table::build(left.clone());
    let mut t = Tape {
        claim: 8,
        ..Default::default()
    };
    first(&list, &idx, &mut t);
    middle(&list, &idx, &mut t);
    dense(&list, idx, &mut t);
    assert_eq!(t.rows.len(), 40);
    let mut pairs = Vec::new();
    for &x in &left {
        for &y in &right {
            pairs.push((x, y, 1u64));
        }
    }
    assert_eq!(pairs.len(), n);
    // Independent expansion in ordinary monomials, including the linear term.
    let mut current = 8;
    let mut groups = 0;
    for i in 0..40 {
        let mut f = [0; 3];
        let r = t.coins[i];
        let mut cross = 0;
        for (x, y, w) in &mut pairs {
            let (a, b) = ((*x >> i) & 1, (*y >> i) & 1);
            if (*x >> (i + 1)) == (*y >> (i + 1)) {
                match (a, b) {
                    (0, 0) => {
                        f[0] = add(f[0], *w);
                        f[1] = sub(f[1], add(*w, *w));
                        f[2] = add(f[2], *w);
                    }
                    (1, 1) => f[2] = add(f[2], *w),
                    _ => {
                        cross += 1;
                        f[1] = add(f[1], *w);
                        f[2] = sub(f[2], *w);
                    }
                }
            }
            *w = mul(*w, mul(line(r, a), line(r, b)));
        }
        assert!(cross > 0);
        groups += cross;
        assert_eq!(t.rows[i], [f[0], f[2]]);
        assert_eq!(current, add(add(f[0], f[0]), add(f[1], f[2])));
        current = add(f[0], mul(r, add(f[1], mul(r, f[2]))));
    }
    assert_eq!(groups, n - 8);
    assert_eq!(t.claim, current);
    assert_ne!(current, 0);
    assert_eq!(pairs.iter().fold(0, |s, row| add(s, row.2)), current);
}
