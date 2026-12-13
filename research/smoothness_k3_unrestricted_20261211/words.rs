use super::*;
pub struct Words {
    pub balls: Vec<HashSet<V>>,
    pub forms: Vec<([i32; 4], usize)>,
}
impl Words {
    pub fn new(a: &[V], k: usize) -> Self {
        let mut balls = vec![HashSet::from([[0; 10]])];
        for _ in 1..=3 {
            let mut b = balls.last().unwrap().clone();
            for &v in balls.last().unwrap() {
                for &x in a {
                    b.insert(add(v, x));
                }
            }
            balls.push(b);
        }
        let mut forms = vec![];
        for mut code in 0..9usize.pow(k as u32) {
            let mut c = [0; 4];
            for x in &mut c[..k] {
                *x = (code % 9) as i32 - 4;
                code /= 9
            }
            let w = c.iter().map(|x| x.unsigned_abs() as usize).sum::<usize>();
            if (1..=4).contains(&w) {
                forms.push((c, 4 - w))
            }
        }
        forms.sort_by_key(|(_, r)| 3 - r);
        Self { balls, forms }
    }
    pub fn hits(&self, d: &[V], r: &[V]) -> Option<([i32; 4], V, V)> {
        for &(c, m) in &self.forms {
            let mut z = [0; 10];
            for (&x, &e) in d.iter().zip(&c) {
                if e != 0 {
                    z = add(z, x.map(|v| v * e))
                }
            }
            for &v in r {
                let u = add(v, neg(z));
                if self.balls[m].contains(&u) {
                    return Some((c, v, u));
                }
            }
        }
        None
    }
    pub fn check(&self, d: &[V], l: &[Vec<V>]) -> usize {
        l.iter()
            .position(|r| self.hits(d, r).is_none())
            .unwrap_or(l.len())
    }
}
