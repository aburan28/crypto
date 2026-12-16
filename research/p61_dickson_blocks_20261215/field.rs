type F = u64;
const P: F = (1 << 61) - 1;
#[inline(always)]
fn add(x: F, y: F) -> F {
    let z = x + y;
    if z >= P {
        z - P
    } else {
        z
    }
}
#[inline(always)]
fn sub(x: F, y: F) -> F {
    if x >= y {
        x - y
    } else {
        x + P - y
    }
}
fn mul(x: F, y: F) -> F {
    let a = x as u128 * y as u128;
    add((a as F) & P, (a >> 61) as F)
}
fn power(mut x: F, mut n: F) -> F {
    let mut r = 1;
    while n != 0 {
        if n & 1 != 0 {
            r = mul(r, x)
        }
        n >>= 1;
        x = mul(x, x);
    }
    r
}
fn lifts(x: F) -> bool {
    let f = add(mul(sub(mul(x, x), 3), x), 0x54aa66b458b77ec);
    assert_ne!(f, 0);
    power(f, (P - 1) / 2) == 1
}
fn roots() -> Vec<F> {
    let mut a = vec![0];
    for _ in 0..10 {
        let mut b = vec![];
        for x in a {
            let u = power(add(x, 2), 1 << 59);
            assert_eq!(mul(u, u), add(x, 2));
            b.extend([u, P - u]);
        }
        a = b;
    }
    a.sort_unstable();
    a.dedup();
    assert_eq!(a.len(), 1024);
    assert!(a[0] > 0);
    assert_eq!(a.iter().filter(|&&x| lifts(x)).count(), 486);
    a
}
