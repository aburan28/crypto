use crate::field::*;

pub fn num(s: K) -> K {
    s.sq().sq() + f(24) * s
}
pub fn den(s: K) -> K {
    f(4) * (s.cube() - f(3))
}
pub fn l(s: K, a: K) -> K {
    (s - a).sq() - f(3) * a.sq()
}
pub fn check_duplication() {
    for a in roots() {
        assert_eq!(den(a), Z);
        // Five distinct inputs determine each degree-four polynomial.
        for s in (0..5).map(f) {
            assert_eq!(num(s) - a * den(s), l(s, a).sq());
        }
    }
}
pub fn carrier(s: K, b: K) -> K {
    den(s) * (num(s) - b * den(s))
}
pub fn roots() -> [K; 3] {
    [U, U.pow(P), U.pow(P * P)]
}
pub fn largest_prime(mut n: i64) -> i64 {
    assert!(n > 1);
    let mut p = 2;
    let mut last = 1;
    while p * p <= n {
        while n % p == 0 {
            last = p;
            n /= p
        }
        p += 1
    }
    n.max(last)
}
#[derive(Clone, Copy)]
pub struct Source {
    pub b: K,
    pub c: K,
    pub beta: [K; 3],
    pub order: i64,
    pub j: K,
}
impl Source {
    pub fn new(b: K) -> Self {
        let a = roots();
        let cs: Vec<_> = (0..P).map(f).filter(|&x| num(x) == b * den(x)).collect();
        assert_eq!(cs.len(), 1);
        let c = cs[0];
        let beta = a.map(|x| x + f(3) * x.sq() * (c - x).inv());
        let w = [c, a[0], a[1], a[2], beta[0], beta[1], beta[2]];
        for (i, &x) in w.iter().enumerate() {
            assert!(!w[..i].contains(&x));
            assert_eq!(carrier(x, b), Z)
        }
        for i in 0..3 {
            assert_eq!(beta[i].pow(P), beta[(i + 1) % 3]);
        }
        let l = (a[2] - b) * (a[1] - b).inv();
        let j = f(256) * (l.sq() - l + O).cube() * (l * (O - l)).sq().inv();
        let order = Q
            + 1
            + K::all()
                .map(|s| ((s - b) * (s - a[1]) * (s - a[2])).chi())
                .sum::<i64>();
        Self {
            b,
            c,
            beta,
            order,
            j,
        }
    }
    pub fn eligible(self) -> bool {
        self.j.pow(P) != self.j && largest_prime(self.order) > P * P
    }
}
